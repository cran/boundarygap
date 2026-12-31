#' Management scenarios: what would correcting a variable gain?
#'
#' For every farm and every variable, the potential yield is recomputed with
#' that variable moved to its optimum (boundary plateau, or to a value you
#' choose through `values`) while the other variables stay as observed. The
#' gain in potential is the minimum of the common ceiling and the boundary
#' yields of all other factors, minus the current potential; it is non-zero
#' only when the variable is (co-)limiting. The expected yield gain assumes each
#' farm keeps its present ratio of actual to potential yield. The variable with
#' the largest gain is the farm's priority; `all` is the gain from optimising
#' every variable.
#'
#' @param object A `bg_analysis` or `bg_analysis_set`.
#' @param newdata Optional records (default: the analysis data).
#' @param ceiling Ceiling type, see [bg_ceiling()].
#' @param values Optional named list giving a target value for some variables
#'   (for example `list(max_LAI = 6)`); other variables go to their plateau.
#' @param drop_constant Ignore constant boundaries.
#' @return An object of class `bg_scenario` with `summary`, `gains` (long
#'   farm-by-variable table) and `farms`.
#' @export
#' @examples
#' \donttest{
#' d <- bg_simulate(400); a <- bg_analysis(d, "yield", c("nitrogen", "sowing_delay"),
#'   screening = FALSE, cv = list(k = 3, repeats = 1), boot = list(B = 0))
#' bg_scenario(a)$summary
#' }
bg_scenario <- function(object, newdata = NULL, ceiling = "mean", values = NULL, drop_constant = TRUE) {
  if (inherits(object, "bg_analysis_set")) {
    parts <- lapply(names(object$analyses), function(g) {
      r <- bg_scenario(object$analyses[[g]], newdata, ceiling, values, drop_constant)
      for (el in c("summary", "gains", "farms")) r[[el]]$group <- g; r })
    return(structure(list(summary = do.call(rbind, lapply(parts, `[[`, "summary")),
                          gains = do.call(rbind, lapply(parts, `[[`, "gains")),
                          farms = do.call(rbind, lapply(parts, `[[`, "farms")),
                          Yp = vapply(parts, `[[`, numeric(1), "Yp")), class = "bg_scenario"))
  }
  data <- newdata %||% object$data
  y <- data[[object$response]]
  fs <- .factor_funs(object, drop_constant)
  fits <- lapply(fs, function(f) f$best$fit)
  cl <- bg_ceiling(object, ceiling, drop_constant = drop_constant)
  Yp <- cl$Yp
  Fs <- Yp * sweep(.potential_matrix(fits, data), 2, cl$fmax, "/")
  Fi <- Fs; Fi[is.na(Fi)] <- Inf
  allna <- rowSums(!is.na(Fs)) == 0
  potf <- function(M) { p <- pmin(apply(M, 1, min), Yp); p[allna] <- NA_real_; p }
  pot <- potf(Fi)
  vars <- names(fits)
  G <- sapply(vars, function(v) {
    F2 <- Fi
    F2[, v] <- if (!is.null(values[[v]])) Yp * predict(fits[[v]], values[[v]]) / cl$fmax[[v]] else Yp
    pmax(potf(F2) - pot, 0)
  })
  G <- matrix(G, nrow = nrow(data), dimnames = list(NULL, vars))
  EG <- (y / pot) * G
  best <- apply(G, 1, function(r) if (all(is.na(r)) || max(r, na.rm = TRUE) <= 1e-9) "none" else vars[which.max(r)])
  gains <- do.call(rbind, lapply(vars, function(v)
    data.frame(row = seq_len(nrow(data)), factor = v, potential_gain = G[, v], expected_yield_gain = EG[, v],
               stringsAsFactors = FALSE)))
  farms <- data.frame(row = seq_len(nrow(data)), actual = y, potential = pot, priority = best,
                      gain_all_potential = Yp - pot, gain_all_expected = (y / pot) * (Yp - pot))
  tci <- function(v) { v <- v[is.finite(v)]; if (length(v) < 3) return(c(NA_real_, NA_real_))
    m <- mean(v); h <- stats::qt(0.975, length(v) - 1) * stats::sd(v) / sqrt(length(v)); c(max(0, m - h), m + h) }
  summ <- do.call(rbind, lapply(vars, function(v) {
    ci <- tci(EG[, v])
    data.frame(factor = v, pct_farms_benefit = 100 * mean(G[, v] > 1e-9, na.rm = TRUE),
               pct_priority = 100 * mean(best == v), mean_potential_gain = mean(G[, v], na.rm = TRUE),
               mean_expected_gain = mean(EG[, v], na.rm = TRUE), gain_lo = ci[1], gain_hi = ci[2],
               mean_gain_if_benefit = if (any(G[, v] > 1e-9, na.rm = TRUE)) mean(EG[G[, v] > 1e-9, v], na.rm = TRUE) else 0,
               total_expected_gain = sum(EG[, v], na.rm = TRUE), stringsAsFactors = FALSE)
  }))
  summ <- rbind(summ, data.frame(factor = "(all optimised)", pct_farms_benefit = 100 * mean(farms$gain_all_potential > 1e-9, na.rm = TRUE),
                                 pct_priority = NA_real_, mean_potential_gain = mean(farms$gain_all_potential, na.rm = TRUE),
                                 mean_expected_gain = mean(farms$gain_all_expected, na.rm = TRUE),
                                 gain_lo = tci(farms$gain_all_expected)[1], gain_hi = tci(farms$gain_all_expected)[2],
                                 mean_gain_if_benefit = NA_real_, total_expected_gain = sum(farms$gain_all_expected, na.rm = TRUE)))
  rownames(summ) <- NULL
  structure(list(summary = summ, gains = gains, farms = farms, Yp = Yp, values = values), class = "bg_scenario")
}

#' @export
print.bg_scenario <- function(x, ...) {
  cat("<bg_scenario> gain from moving each variable to its optimum (others unchanged)\n")
  print(x$summary, row.names = FALSE, digits = 3)
  cat("Expected gains assume each farm keeps its ratio of actual to potential yield; gains of different variables overlap.\n")
  invisible(x)
}

#' Scenario figures
#'
#' `which = "mean"`: expected yield gain per variable (dots with 95% interval,
#' labelled with the share of farms that would benefit); `"priority"`: share of
#' farms for which each variable is the top priority; `"distribution"`: gains
#' among the farms that would benefit.
#'
#' @param x A `bg_scenario` (or an analysis).
#' @param which `"mean"`, `"priority"` or `"distribution"`.
#' @param base_size Font size.
#' @return A ggplot object.
#' @export
plot_scenario <- function(x, which = c("mean", "priority", "distribution"), base_size = 12) {
  which <- match.arg(which)
  if (!inherits(x, "bg_scenario")) x <- bg_scenario(x)
  pal <- bg_palette(); sm <- x$summary; has_g <- "group" %in% names(sm)
  if (which == "mean") {
    d <- sm[sm$factor != "(all optimised)", ]
    d$factor <- factor(d$factor, levels = rev(unique(d$factor[order(-d$mean_expected_gain)])))
    d$lab <- sprintf("%.0f%% of farms", d$pct_farms_benefit)
    p <- ggplot2::ggplot(d, ggplot2::aes(y = factor)) +
      ggplot2::geom_segment(ggplot2::aes(x = 0, xend = mean_expected_gain, yend = factor), colour = "#D5DBE2", linewidth = 1.6, lineend = "round") +
      ggplot2::geom_errorbar(ggplot2::aes(xmin = gain_lo, xmax = gain_hi), width = 0.25, colour = pal[["curve"]], na.rm = TRUE, orientation = "y") +
      ggplot2::geom_point(ggplot2::aes(x = mean_expected_gain), size = 3.6, colour = pal[["curve"]]) +
      ggplot2::geom_text(ggplot2::aes(x = pmax(gain_hi, mean_expected_gain, na.rm = TRUE), label = lab), hjust = -0.15,
                         size = base_size * 0.26, colour = pal[["muted"]]) +
      ggplot2::scale_y_discrete(labels = .lab) +
      ggplot2::scale_x_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(0, 0.3))) +
      ggplot2::labs(x = "expected yield gain per farm (all farms averaged)", y = NULL,
                    title = "What would correcting each variable gain?",
                    subtitle = "Variable moved to its optimum, others unchanged; 95% interval of the mean; label: farms that would benefit") +
      bg_theme(base_size)
    return(if (has_g) p + ggplot2::facet_wrap(~group) else p)
  }
  if (which == "priority") {
    f <- x$farms; f$group <- if (has_g) f$group else "all"
    t <- as.data.frame(table(group = f$group, priority = f$priority), stringsAsFactors = FALSE)
    t$pct <- 100 * t$Freq / ave(t$Freq, t$group, FUN = sum)
    t <- t[t$Freq > 0, ]
    lv <- c(setdiff(unique(t$priority), "none"), "none")
    t$priority <- factor(t$priority, levels = lv)
    cols <- stats::setNames(c(grDevices::colorRampPalette(c("#0072B2", "#E69F00", "#D55E00", "#CC79A7", "#009E73"))(max(1, length(lv) - 1)), "#D5DBE2"), lv)
    return(ggplot2::ggplot(t, ggplot2::aes(group, pct, fill = priority)) +
      ggplot2::geom_col(width = 0.65, colour = "white") +
      ggplot2::geom_text(ggplot2::aes(label = ifelse(pct >= 6, sprintf("%.0f%%", pct), "")), position = ggplot2::position_stack(vjust = 0.5),
                         size = base_size * 0.27, colour = "white", fontface = "bold") +
      ggplot2::scale_fill_manual(values = cols, labels = .lab) + ggplot2::coord_flip() +
      ggplot2::labs(x = NULL, y = "% of farms", title = "First priority per farm",
                    subtitle = "The variable whose correction raises a farm's potential the most ('none': no measured variable is limiting)") +
      bg_theme(base_size))
  }
  g <- x$gains; g <- g[is.finite(g$expected_yield_gain) & g$potential_gain > 1e-9, ]
  if (!nrow(g)) bg_stop("No farm would benefit from correcting a single variable.")
  g$factor <- factor(g$factor, levels = rev(unique(g$factor)))
  p <- ggplot2::ggplot(g, ggplot2::aes(expected_yield_gain, factor)) +
    ggplot2::geom_violin(fill = pal[["sky"]], colour = NA, alpha = 0.55, scale = "width") +
    ggplot2::geom_boxplot(width = 0.14, outlier.shape = NA, colour = pal[["curve"]], fill = "white", linewidth = 0.5) +
    ggplot2::scale_y_discrete(labels = .lab) +
    ggplot2::labs(x = "expected yield gain (farms that would benefit)", y = NULL,
                  title = "Size of the gain among farms that would benefit", subtitle = "Violin: distribution; box: quartiles") +
    bg_theme(base_size)
  if (has_g) p + ggplot2::facet_wrap(~group) else p
}
