#' Pairwise test of equal attainable yield between variables
#'
#' Boundary functions fitted one variable at a time should all reach the same
#' attainable yield. This compares the maxima (plateaus) of every pair of
#' boundaries with a bootstrap test: the difference of the estimates, its
#' percentile 95% interval and a two-sided bootstrap p-value (with multiplicity
#' adjustment). Replicate `b` of every variable uses the same resampled records
#' (or clusters, see `cluster` in [bg_analysis()]), so the differences account for
#' the correlation between the variables.
#'
#' @param object A `bg_analysis` or `bg_analysis_set` run with bootstrap (`boot$B > 0`).
#' @param adjust Multiplicity adjustment passed to [stats::p.adjust()].
#' @param alpha Significance level for the `different` flag.
#' @param drop_constant Ignore variables with constant boundaries.
#' @return A data frame of class `bg_pairtest`.
#' @export
bg_pairwise_ceiling_test <- function(object, adjust = "holm", alpha = 0.05, drop_constant = TRUE) {
  if (inherits(object, "bg_analysis_set")) {
    out <- do.call(rbind, lapply(names(object$analyses), function(g) {
      r <- tryCatch(bg_pairwise_ceiling_test(object$analyses[[g]], adjust, alpha, drop_constant),
                    error = function(e) NULL)
      if (is.null(r)) return(NULL); r$group <- g; as.data.frame(unclass(r)) }))
    return(structure(out, class = c("bg_pairtest", "data.frame")))
  }
  cl <- bg_ceiling(object, "mean", drop_constant = drop_constant)
  fb <- cl$fmax_boot
  if (is.null(fb)) bg_stop("The analysis has no bootstrap replicates (run with boot = list(B = 200)).")
  if (ncol(fb) < 2L) bg_stop("At least two non-constant boundaries are required.")
  cb <- utils::combn(ncol(fb), 2L)
  rows <- lapply(seq_len(ncol(cb)), function(k) {
    i <- cb[1, k]; j <- cb[2, k]
    d <- fb[, i] - fb[, j]; d <- d[is.finite(d)]
    p <- 2 * min(mean(d <= 0), mean(d >= 0)); p <- min(1, max(p, 1 / (length(d) + 1)))
    q <- quantile(d, c(0.025, 0.975))
    data.frame(variable_1 = colnames(fb)[i], variable_2 = colnames(fb)[j],
               Yp_1 = cl$fmax[i], Yp_2 = cl$fmax[j], difference = cl$fmax[i] - cl$fmax[j],
               lo = q[[1]], hi = q[[2]], p = p, stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows); rownames(out) <- NULL
  out$p_adj <- stats::p.adjust(out$p, adjust)
  out$different <- out$p_adj < alpha
  structure(out, class = c("bg_pairtest", "data.frame"))
}

#' @export
print.bg_pairtest <- function(x, ...) {
  cat("<bg_pairtest> bootstrap comparison of boundary maxima; ",
      sum(x$different), " of ", nrow(x), " pairs differ\n", sep = "")
  print.data.frame(as.data.frame(unclass(x)), row.names = FALSE, digits = 3)
  invisible(x)
}

#' Forest plot of pairwise differences between boundary maxima
#' @param x A `bg_pairtest`, `bg_analysis` or `bg_analysis_set`.
#' @param base_size Font size.
#' @return A ggplot object.
#' @export
plot_pairwise <- function(x, base_size = 12) {
  if (!inherits(x, "bg_pairtest")) x <- bg_pairwise_ceiling_test(x)
  d <- as.data.frame(unclass(x))
  d$pair <- paste(.lab(d$variable_1), "\u2212", .lab(d$variable_2))
  d$pair <- factor(d$pair, levels = rev(unique(d$pair)))
  d$sig <- ifelse(d$different, "differs (adjusted p < 0.05)", "compatible")
  pal <- bg_palette()
  p <- ggplot2::ggplot(d, ggplot2::aes(y = pair)) +
    ggplot2::geom_vline(xintercept = 0, colour = pal[["ink"]], linewidth = 0.5) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lo, xmax = hi, colour = sig), width = 0.25, linewidth = 0.8,
                           orientation = "y") +
    ggplot2::geom_point(ggplot2::aes(x = difference, colour = sig), size = 3.2) +
    ggplot2::geom_text(ggplot2::aes(x = hi, label = sprintf("p = %.3f", p_adj)), hjust = -0.15,
                       size = base_size * 0.26, colour = pal[["muted"]]) +
    ggplot2::scale_colour_manual(values = c(compatible = pal[["optimum"]], `differs (adjusted p < 0.05)` = pal[["boundary"]])) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0.05, 0.25))) +
    ggplot2::labs(x = "difference between boundary maxima", y = NULL,
                  title = "Do the boundaries reach the same attainable yield?",
                  subtitle = "Bootstrap 95% interval of each pairwise difference; labels: Holm-adjusted p-values") +
    bg_theme(base_size)
  if ("group" %in% names(d)) p <- p + ggplot2::facet_wrap(~group, scales = "free_y")
  p
}
