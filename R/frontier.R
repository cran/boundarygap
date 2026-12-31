# Maximum-likelihood boundary with a composed error ---------------------------
# y = f(x) + v - u, v ~ N(0, sv^2) (measurement error, symmetric) and u >= 0
# (shortfall caused by all other limiting factors; half-normal or exponential).
# f is the same constrained piecewise-linear family used elsewhere, so the
# result is a `bg_fit` and works with predict(), bg_optimum() and the plots.

#' Log-density of the composed error v - u (half-normal or exponential u).
#' @noRd
.frontier_ll <- function(eps, sv, su, dist) {
  if (dist == "half_normal") {
    s <- sqrt(sv^2 + su^2); lam <- su / sv
    log(2) - log(s) + stats::dnorm(eps / s, log = TRUE) + stats::pnorm(-eps * lam / s, log.p = TRUE)
  } else {
    -log(su) + eps / su + sv^2 / (2 * su^2) + stats::pnorm(-eps / sv - sv / su, log.p = TRUE)
  }
}

#' Maximum-likelihood fit of a frontier for fixed knots.
#' @noRd
.frontier_inner <- function(x, y, knots, spec, x0, xmax, dist, start = NULL) {
  L <- .seg_basis(x, knots, x0, xmax, "clamp")
  sg <- spec$sign
  free <- which(is.na(sg) | sg != 0)
  Lf <- L[, free, drop = FALSE]
  lo <- ifelse(is.na(sg[free]), -Inf, ifelse(sg[free] > 0, 0, -Inf))
  hi <- ifelse(is.na(sg[free]), Inf, ifelse(sg[free] < 0, 0, Inf))
  nf <- length(free); sl <- seq_len(nf) + 1L
  if (is.null(start)) {
    b <- tryCatch(stats::lm.fit(cbind(1, Lf), y)$coefficients, error = function(e) c(max(y), rep(0, nf)))
    b[is.na(b)] <- 0
    res <- y - drop(cbind(1, Lf) %*% b)
    sd0 <- max(stats::sd(res), 1e-6)
    start <- c(max(y) - 0.1 * stats::sd(y), pmin(pmax(b[-1], lo), hi), log(0.5 * sd0), log(sd0))
  }
  nll <- function(p) {
    f <- p[1] + (if (nf) drop(Lf %*% p[sl]) else 0)
    sv <- exp(p[nf + 2]); su <- exp(p[nf + 3])
    v <- -sum(.frontier_ll(y - f, sv, su, dist))
    if (!is.finite(v)) 1e12 else v
  }
  o <- tryCatch(stats::optim(start, nll, method = "L-BFGS-B",
                             lower = c(-Inf, lo, -9, -9), upper = c(Inf, hi, 5, 5),
                             control = list(maxit = 300)), error = function(e) NULL)
  if (is.null(o)) return(list(value = Inf))
  s <- numeric(ncol(L)); s[free] <- o$par[sl]
  list(value = o$value, a = o$par[1], slopes = s, sv = unname(exp(o$par[nf + 2])), su = unname(exp(o$par[nf + 3])), par = o$par)
}

#' Stochastic-frontier boundary with knot refinement.
#' @noRd
.fit_frontier <- function(x, y, model, dist, n_grid, min_seg_frac, min_seg_points, refine) {
  spec <- .model_specs[[model]]
  x0 <- min(x); xmax <- max(x); rng <- xmax - x0
  nk <- spec$nk
  knots <- numeric(0)
  if (nk > 0L) {
    q <- bg_fit_model(x, y, model = model, loss = "quantile", tau = 0.9, n_grid = n_grid,
                      min_seg_frac = min_seg_frac, min_seg_points = min_seg_points, refine = FALSE)
    knots <- q$knots
  }
  sol <- .frontier_inner(x, y, knots, spec, x0, xmax, dist)
  if (nk > 0L && refine) {
    step <- rng / 12
    for (j in seq_len(nk)) {
      lo <- max(knots[j] - step, if (j == 1) x0 + min_seg_frac * rng else knots[j - 1] + min_seg_frac * rng)
      hi <- min(knots[j] + step, if (j == nk) xmax - min_seg_frac * rng else knots[j + 1] - min_seg_frac * rng)
      if (hi - lo < 1e-9) next
      f <- function(k) { kk <- knots; kk[j] <- k; .frontier_inner(x, y, kk, spec, x0, xmax, dist, sol$par)$value }
      o <- optimize(f, c(lo, hi), tol = rng * 1e-3)
      if (o$objective < sol$value - 1e-8) { knots[j] <- o$minimum
        sol <- .frontier_inner(x, y, knots, spec, x0, xmax, dist, sol$par) }
    }
  }
  if (!is.finite(sol$value)) bg_stop("Frontier fit failed for model '", model, "'.")
  k <- 1L + sum(abs(sol$slopes) > 1e-12) + (if (nk) sum(abs(diff(sol$slopes)) > 1e-12) else 0L) + 2L
  structure(list(model = model, spec = spec, a = unname(sol$a), slopes = sol$slopes, knots = unname(knots),
                 x0 = x0, xmax = xmax, loss = sol$value, loss_type = "frontier", tau = NA_real_,
                 n = length(x), k = k, sigma_v = sol$sv, sigma_u = sol$su, dist = dist,
                 loglik = -sol$value, aic = 2 * sol$value + 2 * k,
                 degenerate = sol$su < 0.1 * sol$sv), class = "bg_fit")
}

#' Stochastic-frontier (composed-error) boundary
#'
#' Convenience wrapper around [bg_fit_model()] with `loss = "frontier"`: the
#' boundary is estimated by maximum likelihood from *all* records, assuming
#' `y = f(x) + v - u`, with symmetric measurement error `v` and a one-sided
#' shortfall `u >= 0` (half-normal or exponential) representing every other
#' limiting factor. No binning or boundary-point selection is needed and
#' the likelihood supports AIC comparison and standard errors of the noise
#' components (`sigma_v`, `sigma_u`).
#'
#' This is the stochastic-frontier approach of Aigner et al. (1977), applied
#' to the same shape-constrained boundary family as the rest of the package. It is
#' an alternative to, not a reimplementation of, the censored-normal likelihood of
#' Milne et al. (2006).
#'
#' **Check the skewness.** The frontier is identified only if residuals are
#' negatively skewed. When the estimated shortfall scale is below 10% of the noise
#' scale (`degenerate = TRUE`, flagged by `print()`), the fit collapses to an
#' ordinary mean regression and is *not* a boundary; use quantile or envelope
#' methods instead.
#'
#' @param x,y Numeric vectors.
#' @param model One of [bg_models()].
#' @param dist `"half_normal"` or `"exponential"` distribution of `u`.
#' @param ... Passed to [bg_fit_model()] (`n_grid`, `min_seg_frac`, ...).
#' @return A `bg_fit` with extra elements `sigma_v`, `sigma_u`, `loglik`, `aic`.
#' @export
#' @examples
#' set.seed(1); x <- runif(300, 0, 100)
#' y <- pmin(2 + 0.08 * x, 8) - abs(rnorm(300, 0, 0.8)) + rnorm(300, 0, 0.1)
#' bg_fit_frontier(x, y, "increasing_constant")
bg_fit_frontier <- function(x, y, model = "three_segment", dist = c("half_normal", "exponential"), ...) {
  dist <- match.arg(dist)
  bg_fit_model(x, y, model = model, loss = "frontier", dist = dist, ...)
}
