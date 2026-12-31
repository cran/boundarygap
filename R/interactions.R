#' Relative amplitude of a fitted boundary over its range.
#' @noRd
.strength <- function(fit) {
  xs <- seq(fit$x0, fit$xmax, length.out = 201L); f <- predict(fit, xs)
  (max(f) - min(f)) / max(abs(max(f)), 1e-12)
}

#' Do variables interact? Diagnostics for the one-variable-at-a-time assumption
#'
#' Boundary line analysis treats variables separately. This function checks
#' that assumption in three ways.
#'
#' 1. **Collinearity**: Spearman correlations between the variables.
#' 2. **Co-limitation**: percentage of records for which two variables are
#'    simultaneously within `colim_tol` of the minimum (both nearly limiting).
#' 3. **Boundary shift**: the sample is split at the median of a conditioning
#'    variable `k` and the boundary of variable `j` (same shape, quantile loss)
#'    is refitted in each half. The plateau difference gets a stratified
#'    bootstrap interval and p-value. The *response strength*
#'    (`(max f - min f) / max f`) distinguishes the pattern: under Liebig's law,
#'    where `k` limits, the response to `j` disappears (strength falls with the
#'    plateau: `"Liebig-type"`); under a multiplicative interaction the relative
#'    response persists (`"multiplicative-type"`). The classification is a
#'    heuristic aid, not a formal test.
#'
#' @param object A `bg_analysis` or `bg_analysis_set`.
#' @param newdata Optional data (default: the analysis data).
#' @param tau Quantile of the refitted boundaries (default: the analysis `eval_tau`).
#' @param B Bootstrap replicates for the shift test (0 disables).
#' @param min_n Minimum records per half.
#' @param colim_tol Relative tolerance for co-limitation.
#' @param adjust Multiplicity adjustment for the p-values.
#' @param cores Cores for the bootstrap (not on Windows).
#' @param seed Random seed.
#' @param drop_constant Ignore variables with constant boundaries.
#' @return An object of class `bg_interactions` with `cor`, `colimit` and `shift`.
#' @export
#' @examples
#' \donttest{
#' d <- bg_simulate(500); a <- bg_analysis(d, "yield", c("nitrogen", "irrigations"),
#'   screening = FALSE, cv = list(k = 3, repeats = 1), boot = list(B = 0))
#' bg_interactions(a, B = 20)$shift
#' }
bg_interactions <- function(object, newdata = NULL, tau = NULL, B = 100L, min_n = 30L, colim_tol = 0.05,
                            adjust = "holm", cores = 1L, seed = 1L, drop_constant = TRUE) {
  if (inherits(object, "bg_analysis_set")) {
    parts <- lapply(names(object$analyses), function(g) {
      r <- tryCatch(bg_interactions(object$analyses[[g]], newdata, tau, B, min_n, colim_tol, adjust, cores, seed, drop_constant),
                    error = function(e) NULL)
      if (is.null(r)) return(NULL)
      for (el in c("colimit", "shift")) if (!is.null(r[[el]]) && nrow(r[[el]])) r[[el]]$group <- g
      r$group <- g; r })
    parts <- Filter(Negate(is.null), parts)
    if (!length(parts)) bg_stop("No stratum has two or more non-constant boundaries.")
    return(structure(list(cor = stats::setNames(lapply(parts, `[[`, "cor"), vapply(parts, `[[`, "", "group")),
                          colimit = do.call(rbind, lapply(parts, `[[`, "colimit")),
                          shift = do.call(rbind, lapply(parts, `[[`, "shift"))), class = "bg_interactions"))
  }
  data <- newdata %||% object$data
  fs <- .factor_funs(object, drop_constant); vars <- names(fs)
  if (length(vars) < 2L) bg_stop("At least two non-constant boundaries are required.")
  tau <- tau %||% object$eval_tau
  y <- data[[object$response]]
  cm <- stats::cor(data[vars], method = "spearman", use = "pairwise.complete.obs")
  # Co-limitation: records where two variables are both near the minimum.
  fits <- lapply(fs, function(f) f$best$fit)
  cl <- bg_ceiling(object, "mean", drop_constant = drop_constant)
  Fs <- cl$Yp * sweep(.potential_matrix(fits, data), 2, cl$fmax, "/")
  mn <- suppressWarnings(apply(Fs, 1, min, na.rm = TRUE))
  ok <- is.finite(mn)
  cb <- utils::combn(vars, 2L)
  colim <- do.call(rbind, lapply(seq_len(ncol(cb)), function(i) {
    a <- cb[1, i]; b <- cb[2, i]
    near <- function(v) Fs[, v] <= mn * (1 + colim_tol)
    data.frame(variable_1 = a, variable_2 = b,
               pct_both_near_limiting = 100 * mean(near(a)[ok] & near(b)[ok]),
               pct_1_limiting = 100 * mean(near(a)[ok]), pct_2_limiting = 100 * mean(near(b)[ok]), stringsAsFactors = FALSE)
  }))
  # Boundary shift between low and high halves of the conditioning variable.
  rows <- list()
  idx <- 0L
  for (j in vars) for (k in vars) if (j != k) {
    idx <- idx + 1L
    x <- data[[j]]; z <- data[[k]]
    ok2 <- is.finite(x) & is.finite(y) & is.finite(z)
    x <- x[ok2]; yy <- y[ok2]; z <- z[ok2]
    thr <- stats::median(z); lo <- z <= thr
    model <- fs[[j]]$best$model
    row <- data.frame(variable = j, by = k, split_at = thr, n_low = sum(lo), n_high = sum(!lo),
                      stringsAsFactors = FALSE)
    if (min(sum(lo), sum(!lo)) < min_n) {
      rows[[idx]] <- cbind(row, Yp_low = NA, Yp_high = NA, shift_pct = NA, lo = NA, hi = NA, p = NA,
                           strength_low = NA, strength_high = NA); next
    }
    fitg <- function(i) tryCatch(bg_fit_model(x[i], yy[i], model = model, loss = "quantile", tau = tau,
                                             n_grid = 15L, refine = FALSE), error = function(e) NULL)
    f1 <- fitg(which(lo)); f2 <- fitg(which(!lo))
    if (is.null(f1) || is.null(f2)) {
      rows[[idx]] <- cbind(row, Yp_low = NA, Yp_high = NA, shift_pct = NA, lo = NA, hi = NA, p = NA,
                           strength_low = NA, strength_high = NA); next
    }
    y1 <- bg_optimum(f1)$y_max; y2 <- bg_optimum(f2)$y_max
    d0 <- y1 - y2; ref <- mean(c(y1, y2))
    ci <- c(NA_real_, NA_real_); p <- NA_real_
    if (B > 0L) {
      set.seed(seed + idx)
      il <- which(lo); ih <- which(!lo)
      one <- function(b) {
        a1 <- fitg(sample(il, length(il), TRUE)); a2 <- fitg(sample(ih, length(ih), TRUE))
        if (is.null(a1) || is.null(a2)) NA_real_ else bg_optimum(a1, 201L)$y_max - bg_optimum(a2, 201L)$y_max
      }
      dd <- if (cores > 1L && .Platform$OS.type != "windows") unlist(parallel::mclapply(seq_len(B), one, mc.cores = cores))
            else vapply(seq_len(B), one, numeric(1))
      dd <- dd[is.finite(dd)]
      if (length(dd) > 10L) {
        ci <- 100 * quantile(dd, c(0.025, 0.975), names = FALSE) / ref
        p <- min(1, max(2 * min(mean(dd <= 0), mean(dd >= 0)), 1 / (length(dd) + 1)))
      }
    }
    rows[[idx]] <- cbind(row, Yp_low = y1, Yp_high = y2, shift_pct = 100 * d0 / ref, lo = ci[1], hi = ci[2], p = p,
                         strength_low = .strength(f1), strength_high = .strength(f2))
  }
  sh <- do.call(rbind, rows); rownames(sh) <- NULL
  sh$p_adj <- stats::p.adjust(sh$p, adjust)
  ratio <- sh$strength_low / pmax(sh$strength_high, 1e-9)
  sh$pattern <- ifelse(is.na(sh$p_adj), "not estimable",
                ifelse(sh$p_adj >= 0.05, "no clear shift",
                ifelse(sh$shift_pct < 0 & ratio < 0.6, "Liebig-type (response lost where the other variable limits)",
                ifelse(sh$shift_pct < 0 & ratio >= 0.6, "multiplicative-type (relative response persists)",
                ifelse(sh$shift_pct > 0 & (1 / pmax(ratio, 1e-9)) < 0.6, "Liebig-type (response lost where the other variable limits)",
                ifelse(sh$shift_pct > 0, "multiplicative-type (relative response persists)", "other"))))))
  structure(list(cor = cm, colimit = colim, shift = sh), class = "bg_interactions")
}

#' @export
print.bg_interactions <- function(x, ...) {
  cat("<bg_interactions>\n\nBoundary shifts (median split of the conditioning variable):\n")
  s <- x$shift[, intersect(c("group", "variable", "by", "Yp_low", "Yp_high", "shift_pct", "lo", "hi", "p_adj", "pattern"), names(x$shift))]
  print(s, row.names = FALSE, digits = 3)
  cat("\nCo-limitation:\n"); print(x$colimit, row.names = FALSE, digits = 3)
  invisible(x)
}

#' Interaction figures
#'
#' `which = "shift"`: heat map of the relative plateau shift of the boundary of
#' each variable (rows) between low and high values of every other variable
#' (columns), stars mark adjusted p < 0.05; `"cor"`: Spearman correlations between
#' variables; `"colimit"`: percentage of records where two variables are
#' simultaneously near-limiting.
#'
#' @param x A `bg_interactions` (or an analysis).
#' @param which `"shift"`, `"cor"` or `"colimit"`.
#' @param base_size Font size.
#' @return A ggplot object.
#' @export
plot_interactions <- function(x, which = c("shift", "cor", "colimit"), base_size = 12) {
  which <- match.arg(which)
  if (!inherits(x, "bg_interactions")) x <- bg_interactions(x)
  pal <- bg_palette(); has_g <- "group" %in% names(x$shift)
  if (which == "shift") {
    d <- x$shift
    d$lab <- ifelse(is.na(d$shift_pct), "n/a", sprintf("%+.0f%%%s", d$shift_pct, ifelse(!is.na(d$p_adj) & d$p_adj < 0.05, " *", "")))
    p <- ggplot2::ggplot(d, ggplot2::aes(by, variable, fill = shift_pct)) +
      ggplot2::geom_tile(colour = "white", linewidth = 1) +
      ggplot2::geom_text(ggplot2::aes(label = lab), size = base_size * 0.28, colour = pal[["ink"]]) +
      ggplot2::scale_fill_gradient2(low = "#D55E00", mid = "#F5F7FA", high = "#0072B2", midpoint = 0, na.value = "#F0F2F5",
                                    name = "plateau shift") +
      ggplot2::scale_x_discrete(labels = .lab, position = "top") + ggplot2::scale_y_discrete(labels = .lab) +
      ggplot2::labs(x = "conditioning variable (low vs high half)", y = "boundary of variable",
                    title = "Does the boundary of one variable depend on another?",
                    subtitle = "Plateau when the conditioning variable is low vs high, relative to their mean (* adjusted p < 0.05)") +
      bg_theme(base_size, grid = FALSE) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 0), legend.position = "right")
    return(if (has_g) p + ggplot2::facet_wrap(~group) else p)
  }
  if (which == "colimit") {
    d <- x$colimit
    d2 <- d; names(d2)[1:2] <- c("variable_2", "variable_1"); d <- rbind(d, d2[names(d)])
    p <- ggplot2::ggplot(d, ggplot2::aes(variable_1, variable_2, fill = pct_both_near_limiting)) +
      ggplot2::geom_tile(colour = "white", linewidth = 1) +
      ggplot2::geom_text(ggplot2::aes(label = sprintf("%.0f%%", pct_both_near_limiting)), size = base_size * 0.28) +
      ggplot2::scale_fill_gradient(low = "#EAF3FA", high = "#E88A5B", name = "% records") +
      ggplot2::scale_x_discrete(labels = .lab, position = "top") + ggplot2::scale_y_discrete(labels = .lab) +
      ggplot2::labs(x = NULL, y = NULL, title = "Co-limitation: both variables near the minimum",
                    subtitle = "High values mean the 'one variable at a time' reading is shaky for that pair") +
      bg_theme(base_size, grid = FALSE) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 0), legend.position = "right")
    return(if (has_g) p + ggplot2::facet_wrap(~group) else p)
  }
  cms <- if (is.list(x$cor) && !is.matrix(x$cor)) x$cor else list(all = x$cor)
  d <- do.call(rbind, lapply(names(cms), function(g) {
    m <- cms[[g]]; data.frame(group = g, v1 = rep(colnames(m), each = nrow(m)), v2 = rep(rownames(m), ncol(m)), r = as.vector(m)) }))
  p <- ggplot2::ggplot(d, ggplot2::aes(v1, v2, fill = r)) +
    ggplot2::geom_tile(colour = "white", linewidth = 1) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", r)), size = base_size * 0.28) +
    ggplot2::scale_fill_gradient2(low = "#D55E00", mid = "white", high = "#0072B2", limits = c(-1, 1), name = "Spearman r") +
    ggplot2::scale_x_discrete(labels = .lab, position = "top") + ggplot2::scale_y_discrete(labels = .lab) +
    ggplot2::labs(x = NULL, y = NULL, title = "Correlation between variables") +
    bg_theme(base_size, grid = FALSE) + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 0), legend.position = "right")
  if (length(cms) > 1L) p + ggplot2::facet_wrap(~group) else p
}

#' Boundary of one variable in low and high halves of another
#'
#' @param object A `bg_analysis`.
#' @param predictor Variable whose boundary is drawn.
#' @param by Conditioning variable (split at its median).
#' @param tau Quantile of the refitted boundaries.
#' @param base_size Font size.
#' @return A ggplot object.
#' @export
plot_interaction <- function(object, predictor, by, tau = NULL, base_size = 12) {
  f <- object$factors[[predictor]]; if (is.null(f)) bg_stop("Predictor '", predictor, "' was not analysed.")
  data <- object$data; tau <- tau %||% object$eval_tau
  x <- data[[predictor]]; y <- data[[object$response]]; z <- data[[by]]
  ok <- is.finite(x) & is.finite(y) & is.finite(z); x <- x[ok]; y <- y[ok]; z <- z[ok]
  thr <- stats::median(z); lo <- z <= thr
  lab <- c(sprintf("%s <= %.3g", .lab(by), thr), sprintf("%s > %.3g", .lab(by), thr))
  grp <- factor(ifelse(lo, lab[1], lab[2]), levels = lab)
  cur <- do.call(rbind, lapply(list(lo, !lo), function(i) {
    ft <- bg_fit_model(x[i], y[i], model = f$best$model, loss = "quantile", tau = tau, n_grid = 20L)
    xs <- seq(ft$x0, ft$xmax, length.out = 200); o <- bg_optimum(ft)
    data.frame(x = xs, y = predict(ft, xs), grp = if (identical(i, lo)) lab[1] else lab[2], ymax = o$y_max)
  }))
  cur$grp <- factor(cur$grp, levels = lab)
  pt <- c("#D55E00", "#0072B2"); names(pt) <- lab
  ann <- unique(cur[, c("grp", "ymax")]); ann$label <- sprintf("boundary max %.1f", ann$ymax)
  ggplot2::ggplot() +
    ggplot2::geom_point(data = data.frame(x = x, y = y, grp = grp), ggplot2::aes(x, y, colour = grp), alpha = 0.45, size = 1.7) +
    ggplot2::geom_line(data = cur, ggplot2::aes(x, y, colour = grp), linewidth = 1.4) +
    ggplot2::geom_hline(data = ann, ggplot2::aes(yintercept = ymax, colour = grp), linetype = "22", linewidth = 0.5) +
    ggplot2::geom_text(data = ann, ggplot2::aes(x = -Inf, y = ymax, label = label, colour = grp), hjust = -0.05, vjust = -0.5,
                       size = base_size * 0.28, fontface = "bold", show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = pt) +
    ggplot2::labs(x = .lab(predictor), y = .lab(object$response),
                  title = paste0("Boundary of ", .lab(predictor), " by ", .lab(by)),
                  subtitle = sprintf("Same shape (%s), quantile boundary at tau = %.2f fitted separately in each half", .lab(f$best$model), tau)) +
    bg_theme(base_size)
}
