#' Screen candidate predictors
#'
#' The usual BLA protocol keeps variables whose Pearson correlation with yield
#' exceeds 0.25 (or 0.30). That rule discards variables with an optimum
#' (plateau or peak) response, which are precisely the ones that three-segment
#' boundaries describe. This function therefore also reports a boundary-aware
#' statistic: the pseudo-R1 of Koenker and Machado (1999) for an upper
#' (`tau`) quantile spline of yield on the predictor, and keeps a predictor if
#' either criterion passes (`rule = "either"`).
#'
#' @param data A data frame.
#' @param response Yield column.
#' @param predictors Character vector.
#' @param correlation `"pearson"`, `"spearman"` or `"dcor"` (distance correlation).
#' @param threshold Minimum absolute correlation.
#' @param tau Quantile for the boundary-aware statistic.
#' @param min_rho Minimum quantile pseudo-R1.
#' @param rule `"either"`, `"correlation"` or `"boundary"`.
#' @return A data frame of class `bg_screen` with `r`, `rho_tau`, `selected`.
#' @export
#' @examples
#' d <- bg_simulate(250); bg_screen(d, "yield", c("nitrogen", "sowing_delay", "noise_var"))
bg_screen <- function(data, response, predictors, correlation = c("pearson", "spearman", "dcor"),
                      threshold = 0.25, tau = 0.95, min_rho = 0.05,
                      rule = c("either", "correlation", "boundary")) {
  correlation <- match.arg(correlation); rule <- match.arg(rule)
  bg_check_cols(data, c(response, predictors))
  dcor <- function(a, b) {
    if (length(a) > 1500L) { i <- round(seq(1, length(a), length.out = 1500L)); a <- a[i]; b <- b[i] }
    A <- as.matrix(dist(a)); B <- as.matrix(dist(b))
    cen <- function(M) M - rowMeans(M)[row(M)] - colMeans(M)[col(M)] + mean(M)
    A <- cen(A); B <- cen(B)
    v <- mean(A * B); sqrt(max(v, 0) / sqrt(mean(A * A) * mean(B * B)))
  }
  res <- lapply(predictors, function(v) {
    ok <- is.finite(data[[v]]) & is.finite(data[[response]])
    x <- data[[v]][ok]; y <- data[[response]][ok]
    r <- switch(correlation, pearson = cor(x, y), spearman = cor(x, y, method = "spearman"),
                dcor = dcor(x, y))
    rho <- tryCatch({
      nx <- length(unique(x))
      f1 <- if (nx > 6) suppressWarnings(quantreg::rq(y ~ splines::ns(x, 4), tau = tau)) else
        suppressWarnings(quantreg::rq(y ~ factor(x), tau = tau))
      f0 <- suppressWarnings(quantreg::rq(y ~ 1, tau = tau))
      max(0, 1 - sum(rho_tau(stats::residuals(f1), tau)) / sum(rho_tau(stats::residuals(f0), tau)))
    }, error = function(e) NA_real_)
    data.frame(predictor = v, n = sum(ok), r = r, abs_r = abs(r), rho_tau = rho)
  })
  out <- do.call(rbind, res)
  pass_c <- out$abs_r >= threshold
  pass_b <- !is.na(out$rho_tau) & out$rho_tau >= min_rho
  out$selected <- switch(rule, either = pass_c | pass_b, correlation = pass_c, boundary = pass_b)
  out$reason <- ifelse(pass_c & pass_b, "correlation + boundary", ifelse(pass_c, "correlation",
                       ifelse(pass_b, "boundary only", "not selected")))
  attr(out, "settings") <- list(correlation = correlation, threshold = threshold, tau = tau,
                                min_rho = min_rho, rule = rule)
  class(out) <- c("bg_screen", "data.frame")
  out
}

#' @export
print.bg_screen <- function(x, ...) {
  s <- attr(x, "settings")
  cat("<bg_screen> ", s$correlation, " |r| >= ", s$threshold, " | rho_", s$tau, " >= ", s$min_rho,
      " (rule: ", s$rule, ")\n", sep = "")
  print.data.frame(as.data.frame(unclass(x)), row.names = FALSE, digits = 3)
  invisible(x)
}
