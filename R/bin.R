#' Bin a predictor for boundary-point selection
#'
#' Splits the range of `x` into contiguous classes. Predictors with few distinct
#' values (e.g. number of irrigations) are binned by value. Sparse classes are
#' merged into their smaller neighbour until every class holds at least
#' `min_points` observations.
#'
#' @param x Numeric vector.
#' @param n_bins Target number of classes (the literature suggests 8 to 10).
#' @param method `"quantile"` (equal counts), `"equal_width"`, `"natural"`
#'   (one-dimensional k-means) or `"custom"`.
#' @param breaks Internal break points for `method = "custom"`.
#' @param min_points Minimum observations per class.
#' @param discrete `"auto"`, `TRUE` or `FALSE`: bin by unique value when there are
#'   at most `n_bins` distinct values.
#' @return An object of class `bg_bins` with `index` (class per observation),
#'   `breaks` (internal breaks) and `table`.
#' @export
#' @examples
#' set.seed(2); b <- bg_bin(runif(200, 0, 100), n_bins = 8)
#' b$table
bg_bin <- function(x, n_bins = 10L, method = c("quantile", "equal_width", "natural", "custom"),
                   breaks = NULL, min_points = 5L, discrete = "auto") {
  method <- match.arg(method)
  ok <- is.finite(x)
  xv <- x[ok]
  if (length(unique(xv)) < 2L) bg_stop("x needs at least two distinct values to be binned.")
  ux <- sort(unique(xv))
  use_discrete <- if (identical(discrete, "auto")) length(ux) <= n_bins else isTRUE(discrete)
  if (use_discrete && method != "custom") {
    br <- (ux[-1] + ux[-length(ux)]) / 2
  } else if (method == "equal_width") {
    br <- seq(min(xv), max(xv), length.out = n_bins + 1L)[-c(1L, n_bins + 1L)]
  } else if (method == "quantile") {
    br <- unique(quantile(xv, probs = seq_len(n_bins - 1L) / n_bins, names = FALSE))
    br <- br[br > min(xv) & br < max(xv)]
  } else if (method == "natural") {
    cen <- unique(quantile(xv, (seq_len(n_bins) - 0.5) / n_bins, names = FALSE))
    km <- kmeans(xv, centers = cen, iter.max = 100L)
    cs <- sort(km$centers[, 1])
    br <- (cs[-1] + cs[-length(cs)]) / 2
  } else {
    if (is.null(breaks)) bg_stop("`breaks` is required when method = 'custom'.")
    br <- sort(unique(breaks[breaks > min(xv) & breaks < max(xv)]))
  }
  br <- sort(unique(br))
  repeat {
    b <- findInterval(xv, br) + 1L
    nb <- length(br) + 1L
    cnt <- tabulate(b, nb)
    i <- which.min(cnt)
    if (nb == 1L || cnt[i] >= min_points) break
    drop <- if (i == 1L) 1L else if (i == nb) nb - 1L else if (cnt[i - 1L] <= cnt[i + 1L]) i - 1L else i
    br <- br[-drop]
  }
  index <- rep(NA_integer_, length(x))
  index[ok] <- findInterval(xv, br) + 1L
  nb <- length(br) + 1L
  edges <- c(min(xv), br, max(xv))
  tab <- data.frame(bin = seq_len(nb), lower = edges[-length(edges)], upper = edges[-1],
                    n = tabulate(index[ok], nb))
  tab$mid <- (tab$lower + tab$upper) / 2
  tab$mean_x <- as.numeric(tapply(xv, factor(index[ok], levels = seq_len(nb)), mean))
  structure(list(index = index, breaks = br, table = tab, method = method, discrete = use_discrete),
            class = "bg_bins")
}

#' @export
print.bg_bins <- function(x, ...) {
  cat("<bg_bins> ", nrow(x$table), " classes (", x$method,
      if (x$discrete) ", discrete values", ")\n", sep = "")
  print(x$table, row.names = FALSE, digits = 4)
  invisible(x)
}
