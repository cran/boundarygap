#' Window of x where the boundary attains its maximum (within a tolerance).
#' @noRd
.opt_window <- function(fit, tol = 0, n = 801L) {
  xs <- sort(unique(c(seq(fit$x0, fit$xmax, length.out = n), fit$knots)))
  f <- predict(fit, xs); fm <- max(f)
  idx <- which(f >= (1 - tol) * fm - 1e-9 * max(1, abs(fm)))
  eps <- 1e-9 * max(1, fit$xmax - fit$x0)
  lo <- xs[min(idx)]; hi <- xs[max(idx)]
  # Predictions are held constant outside the fitted range, so a plateau that
  # touches an end of the range extends to infinity on that side.
  if (lo <= fit$x0 + eps) lo <- -Inf
  if (hi >= fit$xmax - eps) hi <- Inf
  c(lower = lo, upper = hi, ymax = fm)
}

#' Trapezoidal integral.
#' @noRd
.trapz <- function(x, v) sum(diff(x) * (utils::head(v, -1) + utils::tail(v, -1)) / 2)

#' Optimal ranges of management variables
#'
#' For every variable, the window of x where the boundary attains its maximum
#' (or, with `tol > 0`, stays within `tol` of it), the bootstrap 95% interval of
#' the window edges, the share of farms below, within and above the window and
#' the mean yield penalty of the farms outside it (cf. columns "Opt." and "Farms
#' out of optimal" in Table 2 of Hajjarpoor et al., 2018).
#'
#' @param object A `bg_analysis` or `bg_analysis_set`.
#' @param newdata Optional data frame of records (default: the analysis data).
#' @param tol Relative tolerance below the boundary maximum that still counts as
#'   optimal (0 = exact plateau).
#' @return An object of class `bg_ranges` (`table` and `farms`).
#' @export
#' @examples
#' \donttest{
#' d <- bg_simulate(400); a <- bg_analysis(d, "yield", c("nitrogen", "sowing_delay"),
#'   screening = FALSE, cv = list(k = 3, repeats = 1), boot = list(B = 20))
#' bg_optimal_ranges(a)
#' }
bg_optimal_ranges <- function(object, newdata = NULL, tol = 0) {
  if (inherits(object, "bg_analysis_set")) {
    parts <- lapply(names(object$analyses), function(g) {
      r <- bg_optimal_ranges(object$analyses[[g]], newdata, tol)
      r$table$group <- g; r$farms$group <- g; r })
    return(structure(list(table = do.call(rbind, lapply(parts, `[[`, "table")),
                          farms = do.call(rbind, lapply(parts, `[[`, "farms"))), class = "bg_ranges"))
  }
  data <- newdata %||% object$data
  tabs <- list(); farms <- list()
  for (f in object$factors) {
    ft <- f$best$fit; w <- .opt_window(ft, tol)
    x <- data[[f$predictor]]; x <- x[is.finite(x)]
    rng <- range(x); eps <- 1e-9 * max(1, diff(rng))
    below <- x < w[["lower"]] - eps; above <- x > w[["upper"]] + eps
    cap <- function(v) pmin(pmax(v, rng[1]), rng[2])
    fy <- predict(ft, x)
    status <- ifelse(below, "below optimum", ifelse(above, "above optimum", "within optimum"))
    bw <- NULL
    if (!is.null(f$boot)) bw <- t(vapply(f$boot$fits, function(bf)
      if (is.null(bf)) c(NA_real_, NA_real_) else unname(.opt_window(bf, tol)[1:2]), numeric(2)))
    q <- function(i) if (is.null(bw)) c(NA_real_, NA_real_) else quantile(bw[, i], c(0.025, 0.975), na.rm = TRUE)
    type <- if (is.infinite(w[["lower"]]) && is.infinite(w[["upper"]])) "flat: no limitation"
            else if (is.infinite(w[["upper"]])) "minimum threshold"
            else if (is.infinite(w[["lower"]])) "maximum threshold" else "optimum window"
    tabs[[f$predictor]] <- data.frame(
      factor = f$predictor, model = ft$model, type = type, x_min = rng[1], x_max = rng[2],
      opt_lower = cap(w[["lower"]]), opt_upper = cap(w[["upper"]]),
      lower_lo = cap(q(1)[1]), lower_hi = cap(q(1)[2]), upper_lo = cap(q(2)[1]), upper_hi = cap(q(2)[2]),
      lower_finite = is.finite(w[["lower"]]), upper_finite = is.finite(w[["upper"]]),
      Yp = w[["ymax"]], pct_below = 100 * mean(below), pct_within = 100 * mean(!below & !above),
      pct_above = 100 * mean(above),
      penalty_below = if (any(below)) mean(w[["ymax"]] - fy[below]) else NA_real_,
      penalty_above = if (any(above)) mean(w[["ymax"]] - fy[above]) else NA_real_,
      row.names = NULL)
    farms[[f$predictor]] <- data.frame(factor = f$predictor, x = x, status = status)
  }
  structure(list(table = do.call(rbind, tabs), farms = do.call(rbind, farms)), class = "bg_ranges")
}

#' @export
print.bg_ranges <- function(x, ...) {
  cat("<bg_ranges> optimal windows of the boundary functions\n")
  print(x$table[, intersect(c("group", "factor", "type", "opt_lower", "opt_upper", "pct_below", "pct_within",
                              "pct_above", "penalty_below", "penalty_above"), names(x$table))],
        row.names = FALSE, digits = 3)
  invisible(x)
}

#' @export
as.data.frame.bg_ranges <- function(x, ...) x$table

#' Lost yield area
#'
#' The "lost yield area" of a variable (Hajjarpoor et al., 2018) is the region
#' between its boundary's plateau and the boundary function over the observed
#' range of the variable: the larger it is, the more attainable yield is
#' forfeited at current practices. Two measures are returned: the geometric
#' share of the rectangle `plateau x range` that is lost (`lost_area_pct`), and
#' the mean loss over the *actual farms* (`mean_loss`, `mean_loss_pct`), which also
#' takes the distribution of farms into account. Bootstrap 95% intervals are
#' given when the analysis has bootstrap replicates.
#'
#' @param object A `bg_analysis` or `bg_analysis_set`.
#' @param newdata Optional data frame of records.
#' @return An object of class `bg_lost` (`table` ordered by importance, `curves`, `farms`).
#' @export
bg_lost_area <- function(object, newdata = NULL) {
  if (inherits(object, "bg_analysis_set")) {
    parts <- lapply(names(object$analyses), function(g) {
      r <- bg_lost_area(object$analyses[[g]], newdata)
      for (el in c("table", "curves", "farms", "ext")) r[[el]]$group <- g; r })
    return(structure(list(table = do.call(rbind, lapply(parts, `[[`, "table")),
                          curves = do.call(rbind, lapply(parts, `[[`, "curves")),
                          farms = do.call(rbind, lapply(parts, `[[`, "farms")),
                          ext = do.call(rbind, lapply(parts, `[[`, "ext"))), class = "bg_lost"))
  }
  data <- newdata %||% object$data
  tabs <- list(); curves <- list(); farms <- list(); ext <- list()
  one <- function(ft, x) {
    xs <- seq(ft$x0, ft$xmax, length.out = 401L); fv <- predict(ft, xs); fm <- max(fv)
    A <- .trapz(xs, fm - fv)
    c(area = A, area_pct = 100 * A / (fm * (ft$xmax - ft$x0)), ymax = fm,
      loss = mean(fm - predict(ft, x)), loss_pct = 100 * mean(fm - predict(ft, x)) / fm)
  }
  for (f in object$factors) {
    ft <- f$best$fit; x <- data[[f$predictor]]; x <- x[is.finite(x)]
    est <- one(ft, x)
    bt <- NULL
    if (!is.null(f$boot)) bt <- do.call(rbind, lapply(f$boot$fits, function(bf) if (is.null(bf)) NULL else one(bf, x)))
    q <- function(k) if (is.null(bt)) c(NA_real_, NA_real_) else quantile(bt[, k], c(0.025, 0.975), na.rm = TRUE)
    tabs[[f$predictor]] <- data.frame(
      factor = f$predictor, model = ft$model, Yp = est[["ymax"]],
      lost_area = est[["area"]], lost_area_pct = est[["area_pct"]],
      lost_area_pct_lo = q("area_pct")[1], lost_area_pct_hi = q("area_pct")[2],
      mean_loss = est[["loss"]], mean_loss_pct = est[["loss_pct"]],
      mean_loss_pct_lo = q("loss_pct")[1], mean_loss_pct_hi = q("loss_pct")[2], row.names = NULL)
    xs <- seq(ft$x0, ft$xmax, length.out = 300L)
    curves[[f$predictor]] <- data.frame(factor = f$predictor, x = xs, f = predict(ft, xs), ymax = est[["ymax"]],
                                        lost_pct = est[["area_pct"]])
    farms[[f$predictor]] <- data.frame(factor = f$predictor, x = x)
    xe <- seq(min(x), max(x), length.out = 300L)
    ext[[f$predictor]] <- data.frame(factor = f$predictor, x = xe, f = predict(ft, xe))
  }
  tb <- do.call(rbind, tabs); tb <- tb[order(-tb$mean_loss_pct), ]; rownames(tb) <- NULL
  structure(list(table = tb, curves = do.call(rbind, curves), farms = do.call(rbind, farms),
                 ext = do.call(rbind, ext)), class = "bg_lost")
}

#' @export
print.bg_lost <- function(x, ...) {
  cat("<bg_lost> lost yield area, ordered by mean loss over the actual farms\n")
  print(x$table, row.names = FALSE, digits = 3)
  cat("Overlapping, not additive: each variable is evaluated on its own.\n")
  invisible(x)
}

#' @export
as.data.frame.bg_lost <- function(x, ...) x$table

#' Distribution of farms relative to the optimal windows
#'
#' Histograms of every variable coloured by position relative to the optimal
#' window (below, within, above), the window shaded, and the bootstrap 95%
#' intervals of its edges as grey bands. Panel titles give the percentages of farms.
#'
#' @param x A `bg_ranges`, or a `bg_analysis` / `bg_analysis_set` (then computed).
#' @param tol Tolerance passed to [bg_optimal_ranges()] when `x` is an analysis.
#' @param base_size Font size.
#' @return A ggplot object.
#' @export
plot_ranges <- function(x, tol = 0, base_size = 12) {
  if (!inherits(x, "bg_ranges")) x <- bg_optimal_ranges(x, tol = tol)
  tb <- x$table; fm <- x$farms
  has_g <- "group" %in% names(tb)
  tb$label <- .lab(tb$factor)
  tb$note <- ifelse(tb$type == "flat: no limitation", "no limitation within the observed range",
                    sprintf("below %.0f%% | within %.0f%% | above %.0f%%", tb$pct_below, tb$pct_within, tb$pct_above))
  key <- if (has_g) paste(tb$group, tb$factor) else tb$factor
  fkey <- if (has_g) paste(fm$group, fm$factor) else fm$factor
  fm$label <- tb$label[match(fkey, key)]
  if (has_g) fm$group <- as.character(fm$group)
  fm$status <- factor(fm$status, levels = c("below optimum", "within optimum", "above optimum"))
  pal <- bg_palette()
  tl <- tb[tb$lower_finite, , drop = FALSE]; tu <- tb[tb$upper_finite, , drop = FALSE]
  p <- ggplot2::ggplot() +
    ggplot2::geom_rect(data = tb, ggplot2::aes(xmin = opt_lower, xmax = opt_upper, ymin = -Inf, ymax = Inf),
                       fill = pal[["optimum"]], alpha = 0.09) +
    ggplot2::geom_rect(data = tl, ggplot2::aes(xmin = lower_lo, xmax = lower_hi, ymin = -Inf, ymax = Inf),
                       fill = "#8C96A3", alpha = 0.30, na.rm = TRUE) +
    ggplot2::geom_rect(data = tu, ggplot2::aes(xmin = upper_lo, xmax = upper_hi, ymin = -Inf, ymax = Inf),
                       fill = "#8C96A3", alpha = 0.30, na.rm = TRUE) +
    ggplot2::geom_histogram(data = fm, ggplot2::aes(x, fill = status), bins = 26, colour = "white", linewidth = 0.25) +
    ggplot2::geom_vline(data = tl, ggplot2::aes(xintercept = opt_lower), colour = pal[["optimum"]], linewidth = 0.8) +
    ggplot2::geom_vline(data = tu, ggplot2::aes(xintercept = opt_upper), colour = pal[["optimum"]], linewidth = 0.8) +
    ggplot2::geom_text(data = tb, ggplot2::aes(x = -Inf, y = Inf, label = note), hjust = -0.04, vjust = 1.6,
                       size = base_size * 0.26, colour = pal[["muted"]], fontface = "italic") +
    ggplot2::scale_fill_manual(values = c(`below optimum` = pal[["boundary"]], `within optimum` = pal[["optimum"]],
                                          `above optimum` = pal[["outlier"]]), drop = FALSE) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, 0.18))) +
    ggplot2::labs(x = NULL, y = "number of farms", title = "Where do farms stand relative to the optimal windows?",
                  subtitle = "Green shading and lines: optimal window | grey bands: bootstrap 95% interval of a window edge") +
    bg_theme(base_size)
  if (has_g) p + ggplot2::facet_grid(group ~ label, scales = "free") else
    p + ggplot2::facet_wrap(~label, scales = "free", ncol = if (nrow(tb) > 4) 3 else 2)
}

#' Lost yield area figures
#'
#' `which = "curves"`: for every variable, the boundary (blue), the plateau
#' (dashed green) and the lost area between them (orange), with a rug of the
#' farms; `which = "rank"`: variables ranked by the mean loss over actual farms
#' (dots with bootstrap 95% intervals) and by geometric lost area (diamonds).
#'
#' @param x A `bg_lost`, or a `bg_analysis` / `bg_analysis_set`.
#' @param which `"curves"` or `"rank"`.
#' @param base_size Font size.
#' @return A ggplot object.
#' @export
plot_lost_area <- function(x, which = c("curves", "rank"), base_size = 12) {
  which <- match.arg(which)
  if (!inherits(x, "bg_lost")) x <- bg_lost_area(x)
  pal <- bg_palette(); tb <- x$table; cv <- x$curves; fm <- x$farms
  has_g <- "group" %in% names(tb)
  if (which == "curves") {
    tb$label <- .lab(tb$factor)
    tb$note <- sprintf("lost area %.0f%% | mean loss over farms %.0f%%", tb$lost_area_pct, tb$mean_loss_pct)
    key_t <- if (has_g) paste(tb$group, tb$factor) else tb$factor
    lk <- function(d) tb$label[match(if (has_g) paste(d$group, d$factor) else d$factor, key_t)]
    cv$label <- lk(cv); fm$label <- lk(fm); ex <- x$ext; ex$label <- lk(ex)
    yl <- c(min(ex$f, cv$f), max(cv$ymax) * 1.01)
    p <- ggplot2::ggplot(cv, ggplot2::aes(x)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = f, ymax = ymax), fill = pal[["boundary"]], alpha = 0.40) +
      ggplot2::geom_hline(ggplot2::aes(yintercept = ymax), colour = pal[["optimum"]], linetype = "22", linewidth = 0.6) +
      ggplot2::geom_line(data = ex, ggplot2::aes(y = f), colour = pal[["curve"]], linewidth = 0.6, linetype = "13") +
      ggplot2::geom_line(ggplot2::aes(y = f), colour = pal[["curve"]], linewidth = 1.3) +
      ggplot2::geom_rug(data = fm, ggplot2::aes(x = x), sides = "b", alpha = 0.25, colour = pal[["muted"]], inherit.aes = FALSE) +
      ggplot2::geom_text(data = tb, ggplot2::aes(x = -Inf, y = Inf, label = note), hjust = -0.04, vjust = 1.6,
                         size = base_size * 0.26, colour = pal[["muted"]], fontface = "italic", inherit.aes = FALSE) +
      ggplot2::coord_cartesian(ylim = yl) +
      ggplot2::labs(x = NULL, y = "attainable yield", title = "Lost yield area by variable",
                    subtitle = "Orange: yield forfeited relative to the plateau over the fitted range | dotted: boundary held constant beyond it | rug: farms") +
      bg_theme(base_size)
    return(if (has_g) p + ggplot2::facet_grid(group ~ label, scales = "free_x")
           else p + ggplot2::facet_wrap(~label, scales = "free_x", ncol = if (nrow(tb) > 4) 3 else 2))
  }
  tb$factor <- factor(tb$factor, levels = rev(unique(tb$factor[order(-tb$mean_loss_pct)])))
  p <- ggplot2::ggplot(tb, ggplot2::aes(y = factor)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = mean_loss_pct, yend = factor), colour = "#D5DBE2", linewidth = 1.6, lineend = "round") +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = mean_loss_pct_lo, xmax = mean_loss_pct_hi), width = 0.25,
                           colour = pal[["curve"]], na.rm = TRUE, orientation = "y") +
    ggplot2::geom_point(ggplot2::aes(x = mean_loss_pct), size = 3.6, colour = pal[["curve"]]) +
    ggplot2::geom_point(ggplot2::aes(x = lost_area_pct), shape = 18, size = 3.8, colour = pal[["boundary"]]) +
    ggplot2::scale_y_discrete(labels = .lab) +
    ggplot2::scale_x_continuous(labels = function(v) paste0(v, "%"), limits = c(0, NA)) +
    ggplot2::labs(x = "% of the plateau yield", y = NULL, title = "Which variables forfeit most yield?",
                  subtitle = "Blue dots: mean loss over actual farms (bootstrap 95% interval) | orange diamonds: geometric lost area") +
    bg_theme(base_size)
  if (has_g) p + ggplot2::facet_wrap(~group) else p
}
