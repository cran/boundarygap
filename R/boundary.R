#' Vertices of the upper convex hull of a point cloud (monotone chain).
#' @noRd
.upper_hull <- function(x, y) {
  d <- data.frame(x = x, y = y)
  d <- d[order(d$x, -d$y), ]
  d <- d[!duplicated(d$x), ]
  x <- d$x; y <- d$y
  h <- integer(0)
  for (i in seq_along(x)) {
    while (length(h) >= 2L) {
      o <- h[length(h) - 1L]; a <- h[length(h)]
      cr <- (x[a] - x[o]) * (y[i] - y[o]) - (y[a] - y[o]) * (x[i] - x[o])
      if (cr >= 0) h <- h[-length(h)] else break
    }
    h <- c(h, i)
  }
  data.frame(x = x[h], y = y[h])
}

#' Select boundary points from vectors (internal engine of bg_boundary_points).
#' @noRd
.boundary_xy <- function(x, y, spec, bins = NULL, n_bins = 10L, bin_method = "quantile",
                         min_points = 5L, x_at = c("mean", "mid", "point"), window = 0.15,
                         weights = c("none", "n", "sqrt_n")) {
  x_at <- match.arg(x_at); weights <- match.arg(weights)
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]; y <- y[ok]
  m <- spec$method; tau <- spec$tau
  if (m %in% c("frontier", "frontier_exp")) {
    pts <- data.frame(x = x, y = y, n = 1L, w = 1, bin = NA_integer_)
    return(structure(list(points = pts, method = spec$id, tau = tau, bins = NULL, loss = "frontier",
                          dist = if (m == "frontier") "half_normal" else "exponential"),
                     class = "bg_points"))
  }
  if (m %in% c("quantreg", "envelope_lp")) {
    pts <- data.frame(x = x, y = y, n = 1L, w = 1, bin = NA_integer_)
    return(structure(list(points = pts, method = spec$id, tau = tau, bins = NULL,
                          loss = if (m == "quantreg") "quantile" else "envelope"),
                     class = "bg_points"))
  }
  if (m == "upper_envelope") {
    h <- .upper_hull(x, y)
    pts <- data.frame(x = h$x, y = h$y, n = NA_integer_, w = 1, bin = NA_integer_)
    return(structure(list(points = pts, method = spec$id, tau = tau, bins = NULL, loss = "ls"),
                     class = "bg_points"))
  }
  if (m == "local_maxima") {
    rng <- diff(range(x)); half <- window * rng / 2
    cen <- seq(min(x), max(x), length.out = max(5L, ceiling(1 / window) * 2L))
    rows <- lapply(cen, function(c0) {
      i <- which(abs(x - c0) <= half)
      if (length(i) < min_points) return(NULL)
      j <- i[which.max(y[i])]
      data.frame(x = x[j], y = y[j], n = length(i))
    })
    pts <- unique(do.call(rbind, rows))
    if (is.null(pts) || nrow(pts) < 3L) bg_stop("Too few windows with enough points for 'local_maxima'.")
    pts$w <- 1; pts$bin <- NA_integer_
    return(structure(list(points = pts, method = spec$id, tau = tau, bins = NULL, loss = "ls"),
                     class = "bg_points"))
  }
  if (is.null(bins) || length(bins$index) != length(ok)) {
    bins <- bg_bin(x, n_bins, bin_method, min_points = min_points)
    idx <- bins$index
  } else idx <- bins$index[ok]
  rows <- lapply(sort(unique(idx[!is.na(idx)])), function(b) {
    i <- which(idx == b)
    if (m == "max") {
      j <- i[which.max(y[i])]; yy <- y[j]
    } else {
      yy <- unname(quantile(y[i], tau, type = 7)); j <- i[which.min(abs(y[i] - yy))]
    }
    xx <- switch(x_at, point = x[j], mean = mean(x[i]), mid = mean(range(x[i])))
    data.frame(x = xx, y = yy, n = length(i), bin = b)
  })
  pts <- do.call(rbind, rows)
  pts$w <- switch(weights, none = 1, n = pts$n, sqrt_n = sqrt(pts$n))
  structure(list(points = pts, method = spec$id, tau = tau, bins = bins, loss = "ls"),
            class = "bg_points")
}

#' Select boundary data points
#'
#' Implements several strategies for obtaining the upper boundary of a
#' scatter of yield against one explanatory variable.
#'
#' * `"max"`: maximum yield in each class.
#' * `"quantile_95"`, `"quantile_99"`: upper quantile of each class (robust to
#'   single extreme values; any `quantile_<percent>` is accepted).
#' * `"upper_envelope"`: vertices of the upper convex hull.
#' * `"local_maxima"`: maxima of overlapping moving windows (no bin edges).
#' * `"quantreg_95"`: no points are selected; all observations are used and the
#'   boundary is fitted by quantile regression (check loss).
#' * `"envelope_lp"`: all observations; the boundary is the lowest curve lying
#'   on or above every observation (linear programming).
#' * `"frontier"`, `"frontier_exp"`: all observations; maximum-likelihood
#'   composed-error (stochastic frontier) boundary with half-normal or
#'   exponential shortfall, see [bg_fit_frontier()].
#'
#' @param data A data frame.
#' @param response,predictor Column names.
#' @param method Method identifier (see Details).
#' @param bins Optional [bg_bin()] object; created if `NULL`.
#' @param n_bins,bin_method,min_points Binning controls, see [bg_bin()].
#' @param x_at Where to place a class's boundary point on the x axis:
#'   class `"mean"`, interval `"mid"`point or the `"point"` observed.
#' @param window Window width (fraction of range) for `"local_maxima"`.
#' @param weights Weight classes by `"none"`, `"n"` or `"sqrt_n"`.
#' @return An object of class `bg_points`.
#' @export
#' @examples
#' d <- bg_simulate(200, seed = 3)
#' p <- bg_boundary_points(d, "yield", "nitrogen", "quantile_95")
#' p
bg_boundary_points <- function(data, response, predictor, method = "quantile_95", bins = NULL,
                               n_bins = 10L, bin_method = "quantile", min_points = 5L,
                               x_at = "mean", window = 0.15, weights = "none") {
  bg_check_cols(data, c(response, predictor))
  .boundary_xy(data[[predictor]], data[[response]], bg_parse_method(method), bins, n_bins,
               bin_method, min_points, x_at, window, weights)
}

#' @export
print.bg_points <- function(x, ...) {
  cat("<bg_points> method = ", x$method, "; ", nrow(x$points), " points; loss = ", x$loss, "\n", sep = "")
  print(utils::head(x$points, 12), row.names = FALSE, digits = 4)
  if (nrow(x$points) > 12) cat("... \n")
  invisible(x)
}
