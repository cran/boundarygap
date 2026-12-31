#' Flag outliers in yield data
#'
#' Boundary line analysis is highly sensitive to outliers, but the upper
#' tail is exactly where the boundary lives, so removing points blindly can
#' bias the result. Points are therefore flagged (not removed) by default and
#' flags are reported by tail.
#'
#' Methods: `standardized_residual` (as in the original BLA protocol; residuals
#' of a quadratic regression of yield on `predictor`), `robust_residual`
#' (median regression on a natural spline, MAD-scaled), `mad` (modified
#' z-score of yield), `iqr` (Tukey fences with multiplier `threshold/2`) and
#' `mahalanobis` (bivariate distance, chi-squared cutoff).
#'
#' @param data A data frame.
#' @param response Yield column.
#' @param predictor Optional predictor column used by residual-based methods.
#' @param methods Character vector of methods.
#' @param threshold Cut-off in SD/MAD units (default 3).
#' @param tail `"both"`, `"upper"` or `"lower"`: which tail may be flagged.
#' @return A data frame (one row per record) with one logical column per method,
#'   `outlier`, `tail` (`"upper"`, `"lower"` or `NA`) and `z` (robust score).
#' @export
#' @examples
#' d <- bg_simulate(150); d$yield[3] <- 30
#' f <- bg_outliers(d, "yield", "nitrogen"); which(f$outlier)
bg_outliers <- function(data, response, predictor = NULL,
                        methods = c("standardized_residual", "robust_residual"),
                        threshold = 3, tail = c("both", "upper", "lower")) {
  tail <- match.arg(tail)
  bg_check_cols(data, c(response, predictor))
  y <- data[[response]]
  x <- if (is.null(predictor)) NULL else data[[predictor]]
  n <- length(y)
  ok <- is.finite(y) & (is.null(x) | is.finite(x))
  flags <- matrix(FALSE, n, length(methods), dimnames = list(NULL, methods))
  zrob <- rep(NA_real_, n)
  sgn <- rep(NA_real_, n)
  for (m in methods) {
    z <- rep(NA_real_, n)
    if (m == "standardized_residual") {
      if (is.null(x)) bg_stop("`predictor` is required for residual methods.")
      fit <- lm(y[ok] ~ stats::poly(x[ok], 2)); z[ok] <- rstandard(fit)
    } else if (m == "robust_residual") {
      if (is.null(x)) bg_stop("`predictor` is required for residual methods.")
      fit <- suppressWarnings(quantreg::rq(y[ok] ~ splines::ns(x[ok], 3), tau = 0.5))
      r <- as.numeric(stats::residuals(fit)); z[ok] <- r / (1.4826 * mad(r, constant = 1) + 1e-12)
      zrob <- z
    } else if (m == "mad") {
      z[ok] <- (y[ok] - median(y[ok])) / (1.4826 * mad(y[ok], constant = 1) + 1e-12)
    } else if (m == "iqr") {
      q <- quantile(y[ok], c(.25, .75)); iq <- diff(q); k <- threshold / 2
      z[ok] <- ifelse(y[ok] > q[2] + k * iq, threshold + 1, ifelse(y[ok] < q[1] - k * iq, -threshold - 1, 0))
    } else if (m == "mahalanobis") {
      if (is.null(x)) bg_stop("`predictor` is required for 'mahalanobis'.")
      xy <- cbind(x[ok], y[ok]); d2 <- mahalanobis(xy, colMeans(xy), cov(xy))
      z[ok] <- sign(y[ok] - mean(y[ok])) * ifelse(d2 > qchisq(0.999, 2), threshold + 1, 0)
    } else bg_stop("Unknown outlier method '", m, "'.")
    up <- !is.na(z) & z > threshold; lo <- !is.na(z) & z < -threshold
    flags[, m] <- switch(tail, both = up | lo, upper = up, lower = lo)
    sgn <- ifelse(is.na(sgn), z, ifelse(abs(z) > abs(sgn) & !is.na(z), z, sgn))
  }
  out <- as.data.frame(flags)
  out$outlier <- rowSums(flags) > 0
  out$tail <- ifelse(out$outlier, ifelse(sgn > 0, "upper", "lower"), NA_character_)
  out$z <- if (all(is.na(zrob))) sgn else zrob
  out
}
