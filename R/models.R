# Boundary-function families -------------------------------------------------
# All models are continuous piecewise-linear functions parameterised by the
# value at the left end (a), the slope of each segment and the knots. Sign
# constraints on segment slopes define the named shapes.

.model_specs <- list(
  constant              = list(nk = 0L, sign = 0),
  linear                = list(nk = 0L, sign = NA_real_),
  increasing_constant   = list(nk = 1L, sign = c(1, 0)),
  constant_decreasing   = list(nk = 1L, sign = c(0, -1)),
  increasing_decreasing = list(nk = 1L, sign = c(1, -1)),
  constant_increasing   = list(nk = 1L, sign = c(0, 1)),
  decreasing_constant   = list(nk = 1L, sign = c(-1, 0)),
  three_segment         = list(nk = 2L, sign = c(1, 0, -1))
)

#' Available boundary-function families
#'
#' @return Character vector of model names: `constant`, `linear`,
#'   `increasing_constant` (linear-plateau), `constant_decreasing`,
#'   `increasing_decreasing`, `constant_increasing`, `decreasing_constant` and
#'   `three_segment` (increasing-constant-decreasing trapezoid).
#' @export
#' @examples
#' bg_models()
bg_models <- function() names(.model_specs)

#' Basis matrix of segment lengths for a continuous piecewise-linear function.
#' @noRd
.seg_basis <- function(x, knots, x0, xmax, extrapolate = "clamp") {
  lo <- c(x0, knots)
  hi <- c(knots, Inf)
  if (extrapolate == "clamp") x <- pmin(pmax(x, x0), xmax)
  L <- vapply(seq_along(lo), function(j) {
    v <- pmin(x, hi[j]) - lo[j]
    if (j > 1L || extrapolate != "linear") v <- pmax(v, 0)
    v
  }, numeric(length(x)))
  matrix(L, nrow = length(x))
}

#' Loss of a fit: weighted least squares, check loss or envelope area.
#' @noRd
.loss_val <- function(res, w, loss, tau) {
  switch(loss,
         ls = sum(w * res^2),
         quantile = sum(w * rho_tau(res, tau)),
         envelope = sum(w * (-res)))
}

#' Solve a weighted regression (least squares or quantile) for a fixed design matrix.
#' @noRd
.lin_solve <- function(X, y, w, loss, tau) {
  if (loss == "ls") {
    f <- tryCatch(lm.wfit(X, y, w), error = function(e) NULL)
    if (is.null(f) || anyNA(f$coefficients)) return(NULL)
    return(unname(f$coefficients))
  }
  f <- tryCatch(suppressWarnings(quantreg::rq.wfit(X, y, tau = tau, weights = w)), error = function(e) NULL)
  if (is.null(f) || anyNA(f$coefficients)) return(NULL)
  unname(f$coefficients)
}

#' Linear-programming envelope fit for fixed knots with shape constraints.
#' @noRd
.solve_envelope <- function(L, y, w, sg) {
  nseg <- ncol(L)
  free <- which(is.na(sg) | sg != 0)
  X <- cbind(1, L[, free, drop = FALSE])
  R <- X
  r <- y
  for (m in seq_along(free)) {
    s <- sg[free[m]]
    if (!is.na(s) && s != 0) {
      e <- numeric(ncol(X)); e[m + 1L] <- s
      R <- rbind(R, e); r <- c(r, 0)
    }
  }
  cf <- tryCatch(quantreg::rq.fit.fnc(X, y, R = R, r = r, tau = 0.5)$coefficients,
                 error = function(e) NULL)
  if (is.null(cf) || anyNA(cf)) return(list(loss = Inf))
  s <- numeric(nseg); s[free] <- cf[-1]
  fit <- drop(X %*% cf)
  list(loss = .loss_val(y - fit, w, "envelope", NA), a = cf[1], slopes = s)
}

#' Constrained fit for fixed knots by enumerating the active sign constraints.
#' @noRd
.solve_knots <- function(x, y, w, knots, spec, x0, xmax, loss, tau) {
  L <- .seg_basis(x, knots, x0, xmax, "clamp")
  sg <- spec$sign
  nseg <- ncol(L)
  if (loss == "envelope") return(.solve_envelope(L, y, w, sg))
  fixed0 <- !is.na(sg) & sg == 0
  cons <- which(!is.na(sg) & sg != 0)
  free <- which(!fixed0)
  grid <- if (length(cons))
    as.matrix(expand.grid(rep(list(c(FALSE, TRUE)), length(cons)))) else matrix(FALSE, 1L, 0L)
  best <- list(loss = Inf)
  for (r in seq_len(nrow(grid))) {
    off <- cons[grid[r, ]]
    use <- setdiff(free, off)
    X <- cbind(1, L[, use, drop = FALSE])
    if (ncol(X) > length(y)) next
    cf <- .lin_solve(X, y, w, loss, tau)
    if (is.null(cf)) next
    s <- numeric(nseg); s[use] <- cf[-1]
    if (length(cons) && any(s[cons] * sg[cons] < -1e-10)) next
    l <- .loss_val(y - drop(X %*% cf), w, loss, tau)
    if (l < best$loss) best <- list(loss = l, a = cf[1], slopes = s)
  }
  best
}

#' Fit one boundary function to (boundary) points
#'
#' Fits a continuous piecewise-linear boundary function with shape constraints.
#' Knots are located by a profile grid search followed by local refinement;
#' for fixed knots the problem is convex and solved exactly (weighted least
#' squares, quantile regression, or a linear-programming envelope).
#'
#' @param x,y Numeric vectors (boundary points, or raw observations when
#'   `loss` is `"quantile"` or `"envelope"`).
#' @param w Optional weights.
#' @param model One of [bg_models()].
#' @param loss `"ls"` (least squares through boundary points), `"quantile"`
#'   (check loss at `tau`), `"envelope"` (linear programme: all points on or
#'   below the curve, minimum area) or `"frontier"` (composed-error maximum
#'   likelihood, see [bg_fit_frontier()]).
#' @param dist Distribution of the one-sided error for `loss = "frontier"`.
#' @param tau Quantile for `loss = "quantile"`.
#' @param n_grid Number of candidate knot positions.
#' @param min_seg_frac Minimum segment width as a fraction of the x-range.
#' @param min_seg_points Minimum number of points per segment.
#' @param refine Refine knots by one-dimensional optimisation.
#' @return An object of class `bg_fit`.
#' @export
#' @examples
#' set.seed(1)
#' x <- runif(60, 0, 100)
#' y <- pmin(2 + 0.08 * x, 8) - rexp(60, 2)
#' f <- bg_fit_model(x, y, model = "increasing_constant", loss = "quantile", tau = 0.95)
#' f
bg_fit_model <- function(x, y, w = NULL, model = "three_segment",
                         loss = c("ls", "quantile", "envelope", "frontier"), tau = 0.95,
                         n_grid = 25L, min_seg_frac = 0.1, min_seg_points = 2L,
                         refine = TRUE, dist = "half_normal") {
  loss <- match.arg(loss)
  if (!model %in% bg_models()) bg_stop("Unknown model '", model, "'.")
  spec <- .model_specs[[model]]
  w <- w %||% rep(1, length(x))
  ok <- is.finite(x) & is.finite(y) & is.finite(w)
  x <- x[ok]; y <- y[ok]; w <- w[ok]
  if (length(x) < 3L) bg_stop("At least 3 points are required to fit a boundary.")
  x0 <- min(x); xmax <- max(x); rng <- xmax - x0
  if (rng <= 0) bg_stop("x has zero range.")
  if (loss == "frontier")
    return(.fit_frontier(x, y, model, dist, n_grid, min_seg_frac, min_seg_points, refine))
  nk <- spec$nk
  knots <- numeric(0)
  obj <- function(kn) .solve_knots(x, y, w, kn, spec, x0, xmax, loss, tau)
  if (nk == 0L) {
    sol <- obj(knots)
  } else {
    g <- seq(x0 + min_seg_frac * rng, xmax - min_seg_frac * rng, length.out = n_grid)
    cand <- if (nk == 1L) matrix(g, ncol = 1L) else {
      ij <- which(upper.tri(diag(length(g))), arr.ind = TRUE)
      ij <- ij[g[ij[, 2]] - g[ij[, 1]] >= min_seg_frac * rng - 1e-12, , drop = FALSE]
      cbind(g[ij[, 1]], g[ij[, 2]])
    }
    okc <- apply(cand, 1, function(k) all(tabulate(findInterval(x, k) + 1L, nk + 1L) >= min_seg_points))
    cand <- cand[okc, , drop = FALSE]
    if (!nrow(cand)) bg_stop("No admissible knot positions; reduce `min_seg_points` or `min_seg_frac`.")
    ls_all <- vapply(seq_len(nrow(cand)), function(i) obj(cand[i, ])$loss, numeric(1))
    if (all(!is.finite(ls_all))) bg_stop("Boundary fit failed for model '", model, "'.")
    knots <- cand[which.min(ls_all), ]
    step <- if (length(g) > 1) g[2] - g[1] else rng / 10
    if (refine) {
      for (pass in 1:2) for (j in seq_len(nk)) {
        lo <- max(knots[j] - step, if (j == 1) x0 + min_seg_frac * rng else knots[j - 1] + min_seg_frac * rng)
        hi <- min(knots[j] + step, if (j == nk) xmax - min_seg_frac * rng else knots[j + 1] - min_seg_frac * rng)
        if (hi - lo < 1e-9) next
        f <- function(k) { kk <- knots; kk[j] <- k; l <- obj(kk)$loss; if (is.finite(l)) l else 1e300 }
        o <- optimize(f, c(lo, hi))
        if (o$objective <= f(knots[j]) + 1e-12) knots[j] <- o$minimum
      }
    }
    sol <- obj(knots)
  }
  if (!is.finite(sol$loss)) bg_stop("Boundary fit failed for model '", model, "'.")
  structure(list(model = model, spec = spec, a = unname(sol$a), slopes = sol$slopes,
                 knots = unname(knots), x0 = x0, xmax = xmax, loss = sol$loss,
                 loss_type = loss, tau = if (loss == "quantile") tau else NA_real_,
                 n = length(x),
                 k = 1L + sum(abs(sol$slopes) > 1e-12) +
                   if (nk) sum(abs(diff(sol$slopes)) > 1e-12) else 0L),
            class = "bg_fit")
}

#' Predict a boundary function
#' @param object A `bg_fit`.
#' @param newdata Numeric vector of x values, or a data frame with column `x`.
#' @param extrapolate `"clamp"` (default; hold the end values), `"linear"` or `"na"`.
#' @param ... Unused.
#' @return Numeric vector of boundary yields.
#' @export
predict.bg_fit <- function(object, newdata, extrapolate = c("clamp", "linear", "na"), ...) {
  extrapolate <- match.arg(extrapolate)
  x <- if (is.data.frame(newdata)) newdata$x else newdata
  L <- .seg_basis(x, object$knots, object$x0, object$xmax,
                  if (extrapolate == "na") "clamp" else extrapolate)
  yhat <- object$a + drop(L %*% object$slopes)
  if (extrapolate == "na") yhat[!is.na(x) & (x < object$x0 | x > object$xmax)] <- NA_real_
  yhat
}

#' Location and level of the boundary maximum
#'
#' @param fit A `bg_fit`.
#' @param n Resolution of the evaluation grid.
#' @return A list with `x_lower`, `x_upper` (the range where the boundary attains
#'   its maximum; a single point for a peak) and `y_max`.
#' @export
bg_optimum <- function(fit, n = 801L) {
  xs <- sort(unique(c(seq(fit$x0, fit$xmax, length.out = n), fit$knots)))
  f <- predict(fit, xs)
  fm <- max(f)
  idx <- which(f >= fm - 1e-7 * max(1, abs(fm)))
  list(x_lower = xs[min(idx)], x_upper = xs[max(idx)], y_max = fm)
}

#' @export
print.bg_fit <- function(x, ...) {
  o <- bg_optimum(x)
  cat("<bg_fit> ", x$model, "  (loss: ", x$loss_type,
      if (!is.na(x$tau)) paste0(", tau = ", x$tau), ", n = ", x$n, ")\n", sep = "")
  cat("  value at x_min : ", format(x$a, digits = 4), "\n", sep = "")
  cat("  segment slopes : ", paste(format(x$slopes, digits = 4), collapse = " | "), "\n", sep = "")
  if (length(x$knots)) cat("  knots          : ", paste(format(x$knots, digits = 4), collapse = " , "), "\n", sep = "")
  if (isTRUE(x$degenerate))
    cat("  NOTE: shortfall scale << noise scale; this frontier degenerates to a mean regression, not a boundary.\n")
  cat("  maximum        : ", format(o$y_max, digits = 4), " at x in [",
      format(o$x_lower, digits = 4), ", ", format(o$x_upper, digits = 4), "]\n", sep = "")
  invisible(x)
}
