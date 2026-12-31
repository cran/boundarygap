#' @keywords internal
"_PACKAGE"

#' @importFrom stats quantile median mad sd lm.wfit predict optimize complete.cases
#'   cor dist ave aggregate kmeans qchisq rbeta runif rnorm setNames var mahalanobis cov coef rstandard lm
#' @importFrom utils combn head tail
NULL

utils::globalVariables(c(
  "x", "y", "xmin", "xmax", "ymin", "ymax", "lo", "hi", "model", "score", "label",
  "factor", "value", "flag", "rank", "part", "pct", "group", "kind", "n", "w",
  "predictor", "abs_r", "rho", "selected", "stat", "rel", "chosen", "bin", "fit",
  "level", "id", "yield_pct", "xpos", "param", "curve", "method", "ytop", "ybot", "tx", "note", "status", "lon", "lat", "limiting", "year", "pct_of_explained", "actual_pct", "explained_pct", "unexplained_pct", "actual", "Yp_pct_of_ref", "what", "v", "variable", "by", "shift_pct", "variable_2", "pct_both_near_limiting", "v1", "v2", "r", "grp", "pair", "sig", "variable_1", "p_adj", "difference", "expected_yield_gain", "mean_expected_gain", "gain_lo", "gain_hi", "lab", "priority", "Freq", "lower_lo", "lower_hi", "upper_lo", "upper_hi", "opt_lower", "opt_upper", "mean_loss_pct", "mean_loss_pct_lo", "mean_loss_pct_hi", "lost_area_pct", "f", "Yp", "Yp_lo", "Yp_hi", "cv_score", "lower", "upper", "val"
))

`%||%` <- function(a, b) if (is.null(a)) b else a

bg_stop <- function(...) stop(paste0(...), call. = FALSE)

bg_check_cols <- function(data, cols, what = "column") {
  if (!is.data.frame(data)) bg_stop("`data` must be a data frame.")
  miss <- setdiff(cols, names(data))
  if (length(miss)) bg_stop("Missing ", what, "(s) in `data`: ", paste(miss, collapse = ", "))
  invisible(TRUE)
}

rho_tau <- function(u, tau) u * (tau - (u < 0))

# Parse a boundary-method identifier such as "quantile_95" or "max".
bg_parse_method <- function(m) {
  m <- as.character(m)[1L]
  valid <- c("max", "quantile", "upper_envelope", "local_maxima", "quantreg", "envelope_lp",
             "frontier", "frontier_exp")
  tau <- NA_real_
  base <- m
  has_suffix <- grepl("_[0-9.]+$", m)
  if (has_suffix) {
    base <- sub("_[0-9.]+$", "", m)
    v <- as.numeric(sub("^.*_", "", m))
    tau <- if (v > 1) v / 100 else v
  }
  if (!base %in% valid)
    bg_stop("Unknown boundary method '", m, "'. Valid: ", paste(valid, collapse = ", "),
            " (append _95 or _99 for quantile/quantreg).")
  if (is.na(tau) && base %in% c("quantile", "quantreg")) tau <- 0.95
  if (!is.na(tau) && (tau <= 0 || tau >= 1)) bg_stop("tau must be in (0, 1).")
  id <- if (base %in% c("quantile", "quantreg")) paste0(base, "_", round(tau * 100)) else base
  list(id = id, method = base, tau = tau)
}

#' Colour palette used by boundarygap graphics
#'
#' A colour-blind-safe palette (Okabe-Ito based) with semantic names.
#' @param name Optional colour name. If `NULL`, the full named vector is returned.
#' @return A named character vector, or a single colour.
#' @export
#' @examples
#' bg_palette()
#' bg_palette("boundary")
bg_palette <- function(name = NULL) {
  pal <- c(curve = "#0072B2", boundary = "#D55E00", raw = "#8C96A3", outlier = "#CC79A7",
           optimum = "#009E73", band = "#E9EEF3", warn = "#E69F00", sky = "#56B4E9",
           ink = "#1F2933", muted = "#6B7785", actual = "#4C7AA8", explained = "#D55E00",
           unexplained = "#E8B96A")
  if (is.null(name)) pal else unname(pal[name])
}
