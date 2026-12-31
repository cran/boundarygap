#' Tidiers for boundarygap objects
#'
#' Methods for the `tidy()` and `glance()` generics (from the `generics`
#' package, re-exported by `broom`). `tidy()` returns one row per estimated
#' quantity and `glance()` returns a one-row (per stratum) model summary.
#'
#' @param x A `bg_analysis`, `bg_analysis_set`, `bg_gap` or `bg_fit`.
#' @param ... Unused.
#' @return A data frame.
#' @name bg_tidiers
#' @examples
#' \donttest{
#' if (requireNamespace("generics", quietly = TRUE)) {
#'   d <- bg_simulate(300)
#'   a <- bg_analysis(d, "yield", "nitrogen", screening = FALSE,
#'                    cv = list(k = 3, repeats = 1), boot = list(B = 0))
#'   generics::tidy(a)
#'   generics::glance(a)
#' }
#' }
NULL

#' @rdname bg_tidiers
#' @exportS3Method generics::tidy
tidy.bg_analysis <- function(x, ...) bg_coef(x)

#' @rdname bg_tidiers
#' @exportS3Method generics::tidy
tidy.bg_analysis_set <- function(x, ...) {
  do.call(rbind, lapply(names(x$analyses), function(g) cbind(group = g, bg_coef(x$analyses[[g]]))))
}

#' @rdname bg_tidiers
#' @exportS3Method generics::glance
glance.bg_analysis <- function(x, ...) {
  sc <- vapply(x$factors, function(f) f$perf$cv_score[f$perf$chosen], numeric(1))
  data.frame(n_records = nrow(x$data), response = x$response, n_predictors = length(x$predictors),
             primary_method = x$primary, eval_tau = x$eval_tau, cv_folds = x$settings$cv$k,
             cv_repeats = x$settings$cv$repeats, bootstrap_B = x$settings$boot$B,
             mean_cv_score = mean(sc), seed = x$seed, stringsAsFactors = FALSE)
}

#' @rdname bg_tidiers
#' @exportS3Method generics::glance
glance.bg_analysis_set <- function(x, ...) {
  do.call(rbind, lapply(names(x$analyses), function(g) cbind(group = g, glance.bg_analysis(x$analyses[[g]]))))
}

#' @rdname bg_tidiers
#' @exportS3Method generics::tidy
tidy.bg_gap <- function(x, ...) x$attribution

#' @rdname bg_tidiers
#' @exportS3Method generics::glance
glance.bg_gap <- function(x, ...) x$summary

#' @rdname bg_tidiers
#' @exportS3Method generics::tidy
tidy.bg_fit <- function(x, ...) {
  o <- bg_optimum(x)
  data.frame(model = x$model, a = x$a, slopes = paste(signif(x$slopes, 4), collapse = " | "),
             knot1 = if (length(x$knots) >= 1L) x$knots[1] else NA_real_,
             knot2 = if (length(x$knots) >= 2L) x$knots[2] else NA_real_,
             y_max = o$y_max, x_opt_lower = o$x_lower, x_opt_upper = o$x_upper, stringsAsFactors = FALSE)
}

#' @rdname bg_tidiers
#' @exportS3Method generics::glance
glance.bg_fit <- function(x, ...) {
  data.frame(model = x$model, loss_type = x$loss_type, n = x$n, n_parameters = x$k, loss = x$loss,
             aic = if (is.null(x$aic)) NA_real_ else x$aic, stringsAsFactors = FALSE)
}
