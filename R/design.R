#' Sample size for a farm survey (Cochran's formula)
#'
#' @param N Population size (number of fields); `Inf` ignores the finite-population correction.
#' @param margin Margin of error (proportion), default 0.05.
#' @param conf Confidence level.
#' @param p Expected proportion (0.5 is the most conservative).
#' @return Integer sample size.
#' @export
#' @examples
#' bg_sample_size(N = 5000)
bg_sample_size <- function(N = Inf, margin = 0.05, conf = 0.95, p = 0.5) {
  z <- stats::qnorm(1 - (1 - conf) / 2)
  n0 <- z^2 * p * (1 - p) / margin^2
  as.integer(ceiling(if (is.finite(N)) n0 / (1 + (n0 - 1) / N) else n0))
}

#' Check that a survey covers the management gradient
#'
#' Boundary line analysis needs farms spanning a wide range of management.
#' This summarises, per predictor (and optionally per zone), the number of
#' distinct values, range, coefficient of variation and the share of
#' observations in the upper third of the range.
#'
#' @param data A data frame.
#' @param predictors Character vector.
#' @param zone Optional zone column.
#' @return A data frame.
#' @export
bg_check_design <- function(data, predictors, zone = NULL) {
  bg_check_cols(data, c(predictors, zone))
  grp <- if (is.null(zone)) rep("all", nrow(data)) else as.character(data[[zone]])
  out <- do.call(rbind, lapply(split(seq_len(nrow(data)), grp), function(i) {
    do.call(rbind, lapply(predictors, function(v) {
      x <- data[[v]][i]; x <- x[is.finite(x)]
      r <- range(x)
      data.frame(zone = grp[i[1]], predictor = v, n = length(x), n_unique = length(unique(x)),
                 min = r[1], max = r[2], cv = sd(x) / abs(mean(x)),
                 pct_upper_third = mean(x > r[1] + 2 * diff(r) / 3) * 100)
    }))
  }))
  rownames(out) <- NULL
  out$flag <- ifelse(out$n_unique < 5 | out$cv < 0.1, "narrow gradient", "")
  out
}
