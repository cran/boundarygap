#' Publication-quality ggplot2 theme
#'
#' @param base_size Base font size.
#' @param grid Show light major grid lines.
#' @return A ggplot2 theme.
#' @export
bg_theme <- function(base_size = 12, grid = TRUE) {
  ink <- bg_palette("ink"); mu <- bg_palette("muted")
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = ink),
      plot.title = ggplot2::element_text(face = "bold", size = base_size * 1.25, hjust = 0),
      plot.subtitle = ggplot2::element_text(colour = mu, size = base_size * 0.9, margin = ggplot2::margin(b = 8)),
      plot.caption = ggplot2::element_text(colour = mu, size = base_size * 0.75, hjust = 0),
      plot.title.position = "plot", plot.caption.position = "plot",
      axis.title = ggplot2::element_text(colour = mu, size = base_size * 0.9),
      axis.text = ggplot2::element_text(colour = mu),
      axis.line = ggplot2::element_line(colour = "#B8C1CC", linewidth = 0.4),
      axis.ticks = ggplot2::element_line(colour = "#B8C1CC", linewidth = 0.3),
      panel.grid.major = if (grid) ggplot2::element_line(colour = "#EEF1F4", linewidth = 0.4) else ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold", hjust = 0, colour = ink),
      legend.position = "top", legend.justification = "left",
      legend.title = ggplot2::element_blank(), legend.key.height = ggplot2::unit(10, "pt"),
      plot.margin = ggplot2::margin(10, 14, 8, 10))
}

#' Replace underscores by spaces for axis and panel labels.
#' @noRd
.lab <- function(x) gsub("_", " ", x)

#' Main boundary-line figure for one predictor
#'
#' Layers: class bands, raw observations (flagged outliers hollow), selected
#' boundary points (sized by class size), fitted boundary with bootstrap 95\%
#' band, labelled knots with intervals, optimum window and a marginal rug.
#'
#' @param object A `bg_analysis`.
#' @param predictor Predictor name (default: the first).
#' @param method,model Optional: show another boundary method/model instead of the chosen one.
#' @param show_bins Draw class bands.
#' @param base_size Font size.
#' @return A ggplot object.
#' @export
plot_factor <- function(object, predictor = NULL, method = NULL, model = NULL,
                        show_bins = TRUE, base_size = 12) {
  predictor <- predictor %||% names(object$factors)[1L]
  f <- object$factors[[predictor]]
  if (is.null(f)) bg_stop("Predictor '", predictor, "' was not analysed.")
  method <- method %||% f$best$method; model <- model %||% f$best$model
  fit <- f$fits[[method]][[model]]; pts <- f$points[[method]]
  pal <- bg_palette()
  d <- data.frame(x = object$data[[predictor]], y = object$data[[object$response]], flag = f$flags)
  d <- d[is.finite(d$x) & is.finite(d$y), ]
  xs <- seq(fit$x0, fit$xmax, length.out = 300L)
  cur <- data.frame(x = xs, y = predict(fit, xs))
  p <- ggplot2::ggplot()
  if (show_bins && !is.null(pts$bins)) {
    tb <- pts$bins$table; tb <- tb[tb$bin %% 2 == 1, ]
    p <- p + ggplot2::geom_rect(data = tb, ggplot2::aes(xmin = lower, xmax = upper, ymin = -Inf, ymax = Inf),
                                fill = pal[["band"]], alpha = 0.55, inherit.aes = FALSE)
  }
  p <- p + ggplot2::geom_point(data = d[!d$flag, ], ggplot2::aes(x, y), colour = pal[["raw"]], alpha = 0.5, size = 1.6)
  if (any(d$flag))
    p <- p + ggplot2::geom_point(data = d[d$flag, ], ggplot2::aes(x, y), colour = pal[["outlier"]], shape = 5, size = 2.3, stroke = 0.8)
  if (!is.null(f$boot) && model == f$best$model && method == f$best$method) {
    rb <- data.frame(x = f$boot$grid, lo = f$boot$ci$lo, hi = f$boot$ci$hi)
    p <- p + ggplot2::geom_ribbon(data = rb, ggplot2::aes(x = x, ymin = lo, ymax = hi), fill = pal[["curve"]], alpha = 0.16)
  }
  o <- bg_optimum(fit)
  ytop <- max(d$y) + 0.03 * diff(range(d$y))
  if (o$x_upper - o$x_lower > 0.02 * (fit$xmax - fit$x0))
    p <- p + ggplot2::annotate("segment", x = o$x_lower, xend = o$x_upper, y = ytop, yend = ytop,
                               colour = pal[["optimum"]], linewidth = 2.2, lineend = "round") +
      ggplot2::annotate("text", x = (o$x_lower + o$x_upper) / 2, y = ytop, label = "boundary plateau",
                        vjust = -0.9, size = base_size * 0.27, colour = pal[["optimum"]], fontface = "bold")
  else
    p <- p + ggplot2::annotate("point", x = o$x_lower, y = ytop, shape = 25, size = 3.5,
                               fill = pal[["optimum"]], colour = "white")
  p <- p + ggplot2::geom_line(data = cur, ggplot2::aes(x, y), colour = pal[["curve"]], linewidth = 1.25)
  if (pts$loss == "ls") {
    pp <- pts$points
    p <- p + ggplot2::geom_point(data = pp, ggplot2::aes(x, y), colour = "white", fill = pal[["boundary"]],
                                 shape = 21, size = if (all(is.na(pp$n))) 3 else 2 + 3 * sqrt(pp$n / max(pp$n, na.rm = TRUE)), stroke = 0.9)
  }
  if (length(fit$knots)) {
    kb <- if (!is.null(f$boot) && model == f$best$model && method == f$best$method) f$boot$knots else NULL
    kd <- data.frame(x = fit$knots, y = predict(fit, fit$knots))
    kd$label <- vapply(seq_along(fit$knots), function(i) {
      s <- sprintf("%.3g", fit$knots[i])
      if (!is.null(kb) && sum(!is.na(kb[, i])) > 5) {
        q <- quantile(kb[, i], c(.025, .975), na.rm = TRUE); s <- sprintf("%s [%.3g, %.3g]", s, q[1], q[2]) }
      s }, "")
    yr <- range(d$y)
    p <- p + ggplot2::geom_vline(xintercept = fit$knots, linetype = "22", colour = pal[["curve"]], linewidth = 0.4) +
      ggplot2::geom_text(data = kd, ggplot2::aes(x = x, y = yr[1], label = label), colour = pal[["curve"]],
                         vjust = -0.6, hjust = 0.5, size = base_size * 0.28, fontface = "bold")
  }
  perf <- f$perf[f$perf$method == method & f$perf$model == model, ]
  p + ggplot2::geom_rug(data = d, ggplot2::aes(x = x), sides = "b", alpha = 0.25, colour = pal[["muted"]]) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = 0.03)) +
    ggplot2::labs(x = .lab(predictor), y = .lab(object$response),
                  title = paste0(.lab(predictor), ": ", .lab(model), " boundary"),
                  subtitle = sprintf("method %s  |  CV check loss %.3f  |  held-out coverage %.1f%%  |  n = %d",
                                     method, perf$cv_score, 100 * perf$cv_coverage, f$n),
                  caption = "Orange: boundary points; blue: fitted boundary with bootstrap 95% band; green: plateau; hollow diamonds: flagged outliers.") +
    bg_theme(base_size)
}

#' All candidate boundary functions for one predictor
#' @param object A `bg_analysis`.
#' @param predictor Predictor name.
#' @param method Boundary method (default: primary).
#' @param base_size Font size.
#' @return A ggplot object (faceted by model; chosen model highlighted).
#' @export
plot_models <- function(object, predictor = NULL, method = NULL, base_size = 11) {
  predictor <- predictor %||% names(object$factors)[1L]
  f <- object$factors[[predictor]]; method <- method %||% f$best$method
  pal <- bg_palette()
  d <- data.frame(x = object$data[[predictor]], y = object$data[[object$response]])
  d <- d[is.finite(d$x) & is.finite(d$y), ]
  perf <- f$perf[f$perf$method == method, ]
  curves <- do.call(rbind, lapply(names(f$fits[[method]]), function(m) {
    ft <- f$fits[[method]][[m]]; if (is.null(ft)) return(NULL)
    xs <- seq(ft$x0, ft$xmax, length.out = 200)
    data.frame(model = m, x = xs, y = predict(ft, xs))
  }))
  lab <- setNames(sprintf("%s%s\nCV %.3f", ifelse(perf$chosen, "\u2713 ", ""), .lab(perf$model), perf$cv_score), perf$model)
  curves$chosen <- perf$chosen[match(curves$model, perf$model)]
  curves$model <- factor(curves$model, levels = perf$model, labels = lab[perf$model])
  pts <- f$points[[method]]$points
  p <- ggplot2::ggplot() +
    ggplot2::geom_point(data = d, ggplot2::aes(x, y), colour = pal[["raw"]], alpha = 0.3, size = 0.9)
  if (f$points[[method]]$loss == "ls")
    p <- p + ggplot2::geom_point(data = pts, ggplot2::aes(x, y), colour = pal[["boundary"]], size = 1.6)
  p + ggplot2::geom_line(data = curves, ggplot2::aes(x, y, colour = chosen), linewidth = 1.1, show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = c(`TRUE` = pal[["curve"]], `FALSE` = "#7A8696")) +
    ggplot2::facet_wrap(~model, nrow = 2) +
    ggplot2::labs(x = .lab(predictor), y = .lab(object$response),
                  title = paste0(.lab(predictor), ": candidate boundary functions"),
                  subtitle = paste0("method ", method, "; lower cross-validated check loss is better")) +
    bg_theme(base_size)
}

#' Cross-validated score heatmap (predictors x models)
#' @param object A `bg_analysis`.
#' @param method Boundary method (default: primary).
#' @param base_size Font size.
#' @return A ggplot object. Tiles show the score relative to each predictor's best; a dot marks the chosen model.
#' @export
plot_cv <- function(object, method = NULL, base_size = 12) {
  method <- method %||% object$primary
  d <- bg_compare(object); d <- d[d$method == method, ]
  d$rel <- ave(d$cv_score, d$predictor, FUN = function(v) v / min(v, na.rm = TRUE))
  d$model <- factor(d$model, levels = object$models)
  ggplot2::ggplot(d, ggplot2::aes(model, predictor, fill = rel)) +
    ggplot2::geom_tile(colour = "white", linewidth = 1) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.2f", cv_score)), size = base_size * 0.27, colour = "#1F2933") +
    ggplot2::geom_point(data = d[d$chosen, ], shape = 21, size = base_size * 0.9, stroke = 1.2, fill = NA, colour = "#1F2933") +
    ggplot2::scale_fill_gradient(low = "#DCEBF7", high = "#E88A5B", name = "score / best", limits = c(1, NA)) +
    ggplot2::scale_x_discrete(labels = .lab, position = "top") +
    ggplot2::labs(x = NULL, y = NULL, title = "Model selection by pipeline cross-validation",
                  subtitle = paste0("Check loss at tau = ", object$eval_tau, " on held-out records; circle = chosen model")) +
    bg_theme(base_size, grid = FALSE) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 30, hjust = 0), legend.position = "right")
}

#' Bootstrap distributions of the boundary parameters
#' @param object A `bg_analysis`.
#' @param predictor Predictor name.
#' @param base_size Font size.
#' @return A ggplot object (knots and boundary maximum).
#' @export
plot_boot <- function(object, predictor = NULL, base_size = 12) {
  predictor <- predictor %||% names(object$factors)[1L]
  f <- object$factors[[predictor]]
  if (is.null(f$boot)) bg_stop("This analysis was run without bootstrap (boot$B = 0).")
  b <- f$boot
  dl <- list(data.frame(param = "boundary maximum", value = b$optimum[, 3]))
  for (i in seq_len(ncol(b$knots))) if (any(!is.na(b$knots[, i])))
    dl[[length(dl) + 1L]] <- data.frame(param = paste0("knot ", i), value = b$knots[, i])
  d <- do.call(rbind, dl); d <- d[is.finite(d$value), ]
  est <- data.frame(param = c("boundary maximum", paste0("knot ", seq_along(f$best$fit$knots))),
                    value = c(bg_optimum(f$best$fit)$y_max, f$best$fit$knots))
  ggplot2::ggplot(d, ggplot2::aes(value)) +
    ggplot2::geom_histogram(bins = 30, fill = bg_palette("sky"), colour = "white", alpha = 0.9) +
    ggplot2::geom_vline(data = est, ggplot2::aes(xintercept = value), colour = bg_palette("boundary"), linewidth = 0.9) +
    ggplot2::facet_wrap(~param, scales = "free", nrow = 1) +
    ggplot2::labs(x = NULL, y = "bootstrap replicates", title = paste0(.lab(predictor), ": bootstrap distributions"),
                  subtitle = sprintf("%d of %d replicates fitted; red line = estimate on full data", b$n_ok, b$B)) +
    bg_theme(base_size)
}

#' Predictor screening plot
#' @param x A `bg_screen` (or a `bg_analysis`).
#' @param base_size Font size.
#' @return A ggplot object.
#' @export
plot_screen <- function(x, base_size = 12) {
  if (inherits(x, "bg_analysis")) x <- x$screen
  if (is.null(x)) bg_stop("No screening results available.")
  s <- attr(x, "settings"); d <- as.data.frame(unclass(x)); d <- d[order(d$abs_r), ]
  d$predictor <- factor(d$predictor, levels = d$predictor)
  pal <- bg_palette()
  ggplot2::ggplot(d, ggplot2::aes(y = predictor)) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = abs_r, yend = predictor, colour = selected), linewidth = 1.3, lineend = "round") +
    ggplot2::geom_point(ggplot2::aes(x = abs_r, colour = selected), size = 3.2) +
    ggplot2::geom_point(ggplot2::aes(x = rho_tau), shape = 18, size = 3.6, colour = pal[["boundary"]]) +
    ggplot2::geom_vline(xintercept = s$threshold, linetype = "22", colour = pal[["muted"]]) +
    ggplot2::scale_colour_manual(values = c(`TRUE` = pal[["curve"]], `FALSE` = "#B8C1CC"), guide = "none") +
    ggplot2::labs(x = paste0("|", s$correlation, " r|  (dots)   and   quantile pseudo-R1 at tau = ", s$tau, "  (orange diamonds)"),
                  y = NULL, title = "Predictor screening",
                  subtitle = "Diamonds reveal optimum-type relationships that linear correlation misses") +
    bg_theme(base_size)
}

#' Outlier diagnostic plot
#' @param object A `bg_analysis`.
#' @param predictor Predictor name.
#' @param base_size Font size.
#' @return A ggplot object.
#' @export
plot_outliers <- function(object, predictor = NULL, base_size = 12) {
  predictor <- predictor %||% names(object$factors)[1L]
  f <- object$factors[[predictor]]
  d <- data.frame(x = object$data[[predictor]], y = object$data[[object$response]], flag = f$flags,
                  tail = if (is.null(f$outlier_info)) NA else f$outlier_info$tail)
  pal <- bg_palette()
  ggplot2::ggplot(d, ggplot2::aes(x, y)) +
    ggplot2::geom_point(colour = pal[["raw"]], alpha = 0.5, size = 1.6) +
    ggplot2::geom_point(data = d[d$flag, ], ggplot2::aes(shape = tail), colour = pal[["outlier"]], size = 3, stroke = 1) +
    ggplot2::scale_shape_manual(values = c(upper = 17, lower = 25), na.value = 1, name = "flagged tail") +
    ggplot2::labs(x = .lab(predictor), y = .lab(object$response), title = paste0(.lab(predictor), ": flagged records"),
                  subtitle = sprintf("%d flagged; upper-tail points shape the boundary, so inspect before removing", sum(d$flag))) +
    bg_theme(base_size)
}

#' Yield-gap figures
#'
#' `plot_gap()` stacks, for every record, the actual yield, the unexplained gap
#' and the explained gap as percentages of the common ceiling `Yp`; every bar
#' sums to exactly 100\%. `plot_attribution()` shows how the explained gap is
#' shared among variables (Shapley values, additive), how often each variable is
#' the limiting one, or the (non-additive) stand-alone gaps. `plot_ceiling()`
#' compares the maxima of the individual boundary functions with the common ceiling.
#'
#' @param x A `bg_gap` (for `plot_ceiling`: a `bg_gap` or a `bg_ceiling`).
#' @param type For `plot_attribution`: `"explained"` (Shapley share of the
#'   explained gap), `"limiting"` (\% of records) or `"standalone"` (mean gap if the
#'   variable alone were optimal; overlapping, not additive).
#' @param base_size Font size.
#' @return A ggplot object.
#' @export
#' @rdname plot_gap
plot_gap <- function(x, base_size = 12) {
  r <- x$records
  r <- r[is.finite(r$potential), ]
  r$ord <- r$actual_pct
  r <- r[order(r$group, r$ord), ]
  r$xpos <- ave(r$row, r$group, FUN = seq_along)
  long <- rbind(
    data.frame(group = r$group, xpos = r$xpos, part = "actual yield", value = r$actual_pct),
    data.frame(group = r$group, xpos = r$xpos, part = "unexplained gap", value = r$unexplained_pct),
    data.frame(group = r$group, xpos = r$xpos, part = "explained gap", value = r$explained_pct))
  long$part <- factor(long$part, levels = c("explained gap", "unexplained gap", "actual yield"))
  pal <- bg_palette()
  yp <- paste(sprintf("%s = %.1f", names(x$Yp) %||% "Yp", unname(x$Yp)), collapse = "; ")
  p <- ggplot2::ggplot(long, ggplot2::aes(xpos, value, fill = part)) +
    ggplot2::geom_col(width = 1, alpha = 0.95) +
    ggplot2::scale_fill_manual(values = c(`actual yield` = pal[["actual"]], `unexplained gap` = pal[["unexplained"]],
                                          `explained gap` = pal[["explained"]])) +
    ggplot2::scale_y_continuous(labels = function(v) paste0(v, "%"), expand = ggplot2::expansion(mult = c(0, 0.02))) +
    ggplot2::labs(x = "records, ordered by actual yield", y = "% of common ceiling (Yp)",
                  title = "Yield gap decomposition",
                  subtitle = sprintf("Common ceiling %s (%s)\nExplained = Yp - potential; unexplained = potential - actual; each bar = 100%%",
                                     yp, x$ceiling_type)) +
    bg_theme(base_size) + ggplot2::theme(axis.text.x = ggplot2::element_blank())
  if (length(unique(r$group)) > 1L) p <- p + ggplot2::facet_wrap(~group, scales = "free_x")
  p
}

#' @rdname plot_gap
#' @export
plot_attribution <- function(x, type = c("explained", "limiting", "standalone"), base_size = 12) {
  type <- match.arg(type)
  a <- x$attribution
  a$val <- switch(type, explained = a$pct_of_explained, limiting = a$pct_limiting, standalone = a$standalone_gap)
  tt <- switch(type, explained = "Share of the explained gap by variable (Shapley, additive)",
               limiting = "How often each variable is the limiting one",
               standalone = "Stand-alone gap per variable (overlapping, not additive)")
  lab <- if (type == "standalone") sprintf("%.1f", a$val) else sprintf("%.0f%%", a$val)
  ord <- tapply(a$val, a$factor, mean, na.rm = TRUE)
  a$factor <- factor(a$factor, levels = names(sort(ord)))
  pal <- grDevices::colorRampPalette(c("#0072B2", "#56B4E9", "#E69F00", "#D55E00", "#CC79A7", "#009E73"))(nlevels(a$factor))
  p <- ggplot2::ggplot(a, ggplot2::aes(factor, val, fill = factor)) +
    ggplot2::geom_col(width = 0.7, show.legend = FALSE) +
    ggplot2::geom_text(ggplot2::aes(label = lab), hjust = -0.15, size = base_size * 0.28, colour = bg_palette("ink")) +
    ggplot2::scale_fill_manual(values = pal) +
    ggplot2::scale_x_discrete(labels = .lab) +
    ggplot2::scale_y_continuous(limits = c(0, NA), expand = ggplot2::expansion(mult = c(0, 0.15))) +
    ggplot2::coord_flip() +
    ggplot2::labs(x = NULL, y = if (type == "standalone") .lab(x$response) else "%", title = tt) + bg_theme(base_size)
  if (length(unique(a$group)) > 1L) p <- p + ggplot2::facet_wrap(~group)
  p
}

#' @rdname plot_gap
#' @export
plot_ceiling <- function(x, base_size = 12) {
  cl <- if (inherits(x, "bg_gap")) x$ceiling else x
  one <- function(cc, g) { t <- cc$table; t$group <- g; t$Yp <- cc$Yp; t$Yp_lo <- cc$ci[1]; t$Yp_hi <- cc$ci[2]; t }
  d <- if (inherits(cl, "bg_ceiling")) one(cl, "all") else do.call(rbind, Map(one, cl, names(cl)))
  d$factor <- factor(d$factor, levels = rev(unique(d$factor)))
  pal <- bg_palette()
  ggplot2::ggplot(d, ggplot2::aes(y = factor)) +
    ggplot2::geom_rect(ggplot2::aes(xmin = Yp_lo, xmax = Yp_hi, ymin = -Inf, ymax = Inf), fill = pal[["optimum"]],
                       alpha = 0.12, na.rm = TRUE) +
    ggplot2::geom_vline(ggplot2::aes(xintercept = Yp), colour = pal[["optimum"]], linewidth = 0.9) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lo, xmax = hi), width = 0.25, colour = pal[["curve"]], na.rm = TRUE,
                           orientation = "y") +
    ggplot2::geom_point(ggplot2::aes(x = ymax), size = 3.2, colour = pal[["curve"]]) +
    ggplot2::labs(x = "boundary maximum (potential yield) per variable", y = NULL,
                  title = "Do the boundaries agree on the attainable yield?",
                  subtitle = "Blue: maximum of each boundary with bootstrap 95% interval; green: common ceiling with its interval") +
    bg_theme(base_size) + (if (length(unique(d$group)) > 1L) ggplot2::facet_wrap(~group) else NULL)
}

#' Plot method for boundary line analyses
#' @param x A `bg_analysis`.
#' @param which One of `"factor"`, `"models"`, `"cv"`, `"boot"`, `"screen"`, `"outliers"`.
#' @param predictor Predictor name where relevant.
#' @param ... Passed to the underlying function.
#' @return A ggplot object.
#' @export
plot.bg_analysis <- function(x, which = c("factor", "models", "cv", "boot", "screen", "outliers"),
                             predictor = NULL, ...) {
  which <- match.arg(which)
  switch(which, factor = plot_factor(x, predictor, ...), models = plot_models(x, predictor, ...),
         cv = plot_cv(x, ...), boot = plot_boot(x, predictor, ...), screen = plot_screen(x, ...),
         outliers = plot_outliers(x, predictor, ...))
}

#' @export
plot.bg_gap <- function(x, which = c("gap", "attribution", "ceiling"), ...) {
  which <- match.arg(which)
  switch(which, gap = plot_gap(x, ...), attribution = plot_attribution(x, ...), ceiling = plot_ceiling(x, ...))
}

#' Save a boundarygap figure with sensible defaults
#' @param plot A ggplot object.
#' @param file Output file (png, pdf, svg, tiff).
#' @param width,height Size in inches.
#' @param dpi Resolution for raster formats.
#' @return Invisibly, `file`.
#' @export
bg_save <- function(plot, file, width = 7.5, height = 5, dpi = 300) {
  ggplot2::ggsave(file, plot, width = width, height = height, dpi = dpi, bg = "white")
  invisible(file)
}
