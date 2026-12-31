#' Select the factors that enter gap calculations (non-constant boundaries).
#' @noRd
.factor_funs <- function(object, drop_constant = TRUE) {
  fs <- object$factors
  all_const <- FALSE
  if (drop_constant) {
    keep <- vapply(fs, function(f) f$best$model != "constant", logical(1))
    if (any(keep)) fs <- fs[keep] else all_const <- TRUE
  }
  # When every boundary is constant (no variable limits yield, Eq. 1 of Hajjarpoor et al.),
  # all variables are kept: their relative response is 1, so the explained gap is 0.
  attr(fs, "all_constant") <- all_const
  fs
}

#' Matrix of boundary yields, one column per factor, evaluated at the data.
#' @noRd
.potential_matrix <- function(fits, data) {
  F <- vapply(names(fits), function(v) predict(fits[[v]], data[[v]]), numeric(nrow(data)))
  matrix(F, nrow = nrow(data), dimnames = list(NULL, names(fits)))
}

#' Row-wise minimum and the column that attains it (limiting factor).
#' @noRd
.row_min <- function(F) {
  allna <- rowSums(!is.na(F)) == 0
  F2 <- F; F2[is.na(F2)] <- Inf
  m <- apply(F2, 1, min); m[allna] <- NA_real_
  lim <- colnames(F)[apply(F2, 1, which.min)]; lim[allna] <- NA_character_
  list(pot = m, limiting = lim)
}

#' Common ceiling of the boundary functions for a given ceiling type.
#' @noRd
.ceiling_value <- function(type, y, R, fmax, prob, tau) {
  switch(type,
    joint = {
      m <- suppressWarnings(apply(R, 1, min, na.rm = TRUE))
      ok <- is.finite(m) & is.finite(y) & m > 0
      unname(suppressWarnings(quantreg::rq.fit.br(cbind(m[ok]), y[ok], tau = tau)$coefficients)[1])
    },
    mean = mean(fmax), median = median(fmax),
    observed = max(y, na.rm = TRUE),
    quantile = unname(quantile(y, prob, na.rm = TRUE)))
}

#' Common yield ceiling for several boundary functions
#'
#' Boundary functions fitted one variable at a time reach different maximum
#' levels (`ymax_j`), although in theory they all estimate the same attainable
#' (potential) yield. This function (i) turns each boundary into a *relative*
#' response `r_j(x) = f_j(x) / ymax_j` in (0, 1], (ii) estimates one common
#' ceiling `Yp`, and (iii) reports whether the factor-specific maxima are
#' statistically compatible with it.
#'
#' Ceiling types: `"mean"` (default) / `"median"` of the factor-specific maxima
#' (the averaging used by Hajjarpoor et al., 2018, and the most conservative
#' choice, since it stays within the range supported by the data);
#' `"joint"` estimates `Yp` by quantile regression of yield on
#' `m_i = min_j r_j(x_ij)` through the origin, i.e. the Liebig boundary
#' `Yp * min_j r_j` is fitted to all records at once; this is an extrapolation
#' to a farm that is optimal for every variable simultaneously and is best used
#' as a sensitivity analysis;
#' `"observed"` maximum yield; `"quantile"` of observed yield (`prob`).
#'
#' @param object A `bg_analysis`.
#' @param type Ceiling type.
#' @param tau Quantile for `"joint"` (default: the analysis `eval_tau`).
#' @param prob Probability for `"quantile"`.
#' @param drop_constant Ignore factors whose chosen boundary is constant.
#' @return A list of class `bg_ceiling`: `Yp`, `ci` (bootstrap 95\% interval),
#'   `table` (per-factor maxima with intervals and a compatibility flag),
#'   `fmax_boot`, `draws`.
#' @export
bg_ceiling <- function(object, type = c("mean", "joint", "median", "observed", "quantile"),
                       tau = NULL, prob = 0.99, drop_constant = TRUE) {
  type <- match.arg(type)
  tau <- tau %||% object$eval_tau
  fs <- .factor_funs(object, drop_constant)
  fits <- lapply(fs, function(f) f$best$fit)
  fmax <- vapply(fits, function(f) bg_optimum(f)$y_max, numeric(1))
  data <- object$data; y <- data[[object$response]]
  R <- sweep(.potential_matrix(fits, data), 2, fmax, "/")
  Yp <- .ceiling_value(type, y, R, fmax, prob, tau)
  Bs <- min(vapply(fs, function(f) if (is.null(f$boot)) 0L else length(f$boot$fits), integer(1)))
  draws <- NULL; fmax_b <- NULL
  if (Bs > 0L) {
    out <- lapply(seq_len(Bs), function(b) {
      fb <- lapply(fs, function(f) f$boot$fits[[b]])
      if (any(vapply(fb, is.null, logical(1)))) return(NULL)
      fm <- vapply(fb, function(f) bg_optimum(f, 201L)$y_max, numeric(1))
      Rb <- sweep(.potential_matrix(fb, data), 2, fm, "/")
      list(fm = fm, Yp = .ceiling_value(type, y, Rb, fm, prob, tau))
    })
    out <- Filter(Negate(is.null), out)
    if (length(out)) {
      fmax_b <- do.call(rbind, lapply(out, `[[`, "fm")); draws <- vapply(out, `[[`, numeric(1), "Yp")
    }
  }
  q <- function(v) if (is.null(v)) c(NA_real_, NA_real_) else quantile(v, c(0.025, 0.975), na.rm = TRUE)
  tab <- data.frame(factor = names(fits), ymax = unname(fmax),
                    lo = if (is.null(fmax_b)) NA_real_ else apply(fmax_b, 2, function(v) q(v)[1]),
                    hi = if (is.null(fmax_b)) NA_real_ else apply(fmax_b, 2, function(v) q(v)[2]),
                    row.names = NULL)
  tab$diff_from_Yp_pct <- 100 * (tab$ymax - Yp) / Yp
  tab$compatible <- ifelse(is.na(tab$lo), NA, Yp >= tab$lo & Yp <= tab$hi)
  structure(list(Yp = Yp, type = type, ci = q(draws), table = tab, fmax = fmax, fmax_boot = fmax_b,
                 draws = draws, tau = tau, prob = prob), class = "bg_ceiling")
}

#' @export
print.bg_ceiling <- function(x, ...) {
  cat("<bg_ceiling> common ceiling Yp = ", format(x$Yp, digits = 4), " (", x$type, ")",
      if (!anyNA(x$ci)) sprintf("; 95%% CI [%.2f, %.2f]", x$ci[1], x$ci[2]), "\n", sep = "")
  print(x$table, row.names = FALSE, digits = 4)
  cat("compatible = the common ceiling lies inside the factor's bootstrap interval.\n")
  invisible(x)
}

#' Exact Shapley values of the game v(S) = Yp - min over S of the boundary yields.
#' @noRd
.shapley <- function(F, Yp) {
  n <- nrow(F); J <- ncol(F)
  if (J > 12L) bg_stop("Shapley attribution supports at most 12 factors.")
  F[is.na(F)] <- Inf
  nm <- 2^J
  bits <- 2^(seq_len(J) - 1L)
  M <- matrix(Yp, n, nm)
  for (mk in seq_len(nm - 1L)) {
    idx <- which(bitwAnd(mk, bits) > 0)
    M[, mk + 1L] <- pmin(Yp, Reduce(pmin, lapply(idx, function(j) F[, j])))
  }
  w <- function(s) factorial(s) * factorial(J - s - 1L) / factorial(J)
  phi <- matrix(0, n, J)
  for (mk in 0:(nm - 1L)) {
    s <- sum(bitwAnd(mk, bits) > 0)
    for (j in seq_len(J)) if (bitwAnd(mk, bits[j]) == 0)
      phi[, j] <- phi[, j] + w(s) * (M[, mk + 1L] - M[, mk + bits[j] + 1L])
  }
  phi
}

#' Potential yield by Liebig's law of the minimum with a common ceiling
#'
#' @param object A `bg_analysis`.
#' @param newdata Optional data frame (default: analysis data).
#' @param ceiling Ceiling type, see [bg_ceiling()].
#' @param drop_constant Ignore constant boundaries.
#' @return A data frame: relative response of each factor (`r_<factor>`),
#'   `potential`, `limiting`, `extrapolated`; attribute `Yp`.
#' @export
bg_potential <- function(object, newdata = NULL, ceiling = "mean", drop_constant = TRUE) {
  data <- newdata %||% object$data
  cl <- bg_ceiling(object, ceiling, drop_constant = drop_constant)
  fs <- .factor_funs(object, drop_constant)
  bg_check_cols(data, names(fs), "predictor column")
  fits <- lapply(fs, function(f) f$best$fit)
  Fs <- cl$Yp * sweep(.potential_matrix(fits, data), 2, cl$fmax, "/")
  rm <- .row_min(Fs)
  ext <- Reduce(`|`, lapply(names(fits), function(v) {
    x <- data[[v]]; !is.na(x) & (x < fits[[v]]$x0 | x > fits[[v]]$xmax) }))
  out <- as.data.frame(Fs); names(out) <- paste0("f_", names(fits))
  out$potential <- pmin(rm$pot, cl$Yp); out$limiting <- rm$limiting; out$extrapolated <- ext
  attr(out, "Yp") <- cl$Yp
  out
}

#' Yield gap decomposition with a common ceiling
#'
#' With a common ceiling `Yp` (see [bg_ceiling()]) and relative boundary
#' responses `r_j`, each record has
#' `potential_i = Yp * min_j r_j(x_ij)` and
#'
#' * **explained gap** `Yp - potential` (caused by the measured variables),
#' * **unexplained gap** `potential - actual` (other causes),
#'
#' so that `actual + unexplained + explained = Yp` for every record (actual
#' yield above `Yp` is truncated). Expressed as percentages of `Yp`, the three
#' parts therefore add up to exactly 100\%.
#'
#' **Attribution.** Gaps computed for each variable on its own (`Yp - f_j(x_j)`,
#' the quantity tabulated per variable by Hajjarpoor et al. 2018) overlap and
#' are *not additive*: under Liebig's law only the most limiting variable
#' bites, so their sum exceeds the total gap. They are reported as
#' `standalone_gap`. The additive decomposition is the Shapley value of the
#' cooperative game in which the value of a factor subset is the common
#' potential yield minus the minimum boundary yield among that subset: it divides the explained
#' gap of each record among the variables so that the shares sum to it exactly.
#' `mean_gain` is the average yield gained by correcting that variable alone.
#'
#' @param object A `bg_analysis` or `bg_analysis_set`.
#' @param newdata Optional new records.
#' @param ceiling Ceiling type (see [bg_ceiling()]); `"mean"` by default.
#' @param ceiling_prob Probability for `ceiling = "quantile"`.
#' @param by Optional column of `data` for grouped summaries.
#' @param drop_constant Ignore constant boundaries.
#' @param opt_tol A record is "out of the optimum" for a variable if it lies more
#'   than this fraction below the variable's boundary maximum (default 1\%).
#' @return An object of class `bg_gap`.
#' @export
#' @examples
#' \donttest{
#' d <- bg_simulate(400); a <- bg_analysis(d, "yield", c("nitrogen", "irrigations"),
#'   cv = list(k = 3, repeats = 1), boot = list(B = 20), screening = FALSE)
#' bg_gap(a, by = "zone")
#' }
bg_gap <- function(object, newdata = NULL, ceiling = c("mean", "joint", "median", "observed", "quantile"),
                   ceiling_prob = 0.99, by = NULL, drop_constant = TRUE, opt_tol = 0.01) {
  ceiling <- match.arg(ceiling)
  if (inherits(object, "bg_analysis_set")) {
    gs <- lapply(object$analyses, bg_gap, newdata = NULL, ceiling = ceiling, ceiling_prob = ceiling_prob,
                 by = NULL, drop_constant = drop_constant, opt_tol = opt_tol)
    comb <- function(el) do.call(rbind, lapply(names(gs), function(g) {
      d <- gs[[g]][[el]]; if (is.null(d)) return(NULL)
      d <- d[, !grepl("^shap_", names(d)), drop = FALSE]; d$group <- g; d }))
    recs <- comb("records")
    return(structure(list(records = recs, attribution = comb("attribution"), summary = comb("summary"),
                          uncertainty = comb("uncertainty"), Yp = vapply(gs, `[[`, numeric(1), "Yp"),
                          ceiling = lapply(gs, `[[`, "ceiling"), ceiling_type = ceiling,
                          factors = unique(unlist(lapply(gs, `[[`, "factors"))),
                          response = object$analyses[[1]]$response, by = object$by, sets = gs),
                     class = "bg_gap"))
  }
  data <- newdata %||% object$data
  y <- data[[object$response]]
  fs <- .factor_funs(object, drop_constant)
  all_const <- isTRUE(attr(fs, "all_constant"))
  fits <- lapply(fs, function(f) f$best$fit)
  cl <- bg_ceiling(object, ceiling, prob = ceiling_prob, drop_constant = drop_constant)
  Yp <- cl$Yp
  R <- sweep(.potential_matrix(fits, data), 2, cl$fmax, "/")
  Fs <- Yp * R
  rm <- .row_min(Fs)
  if (all_const) rm$limiting[] <- NA_character_   # no variable limits yield
  pot <- pmin(rm$pot, Yp)
  ext <- Reduce(`|`, lapply(names(fits), function(v) {
    x <- data[[v]]; !is.na(x) & (x < fits[[v]]$x0 | x > fits[[v]]$xmax) }))
  total <- pmax(Yp - y, 0)
  expl_full <- Yp - pot
  expl <- pmin(expl_full, total)
  unexpl <- pmax(pot - y, 0)
  J <- ncol(Fs)
  phi <- .shapley(Fs, Yp)
  ratio <- ifelse(expl_full > 1e-12, expl / expl_full, 0)
  phi <- phi * ratio
  Fi <- Fs; Fi[is.na(Fi)] <- Inf
  gain <- vapply(seq_len(J), function(j) {
    oth <- if (J > 1L) apply(Fi[, -j, drop = FALSE], 1, min) else rep(Yp, nrow(Fi))
    pmax(pmin(oth, Yp) - pmin(rm$pot, Yp), 0) }, numeric(nrow(Fi)))
  gain <- matrix(gain, nrow = nrow(Fi))
  standalone <- pmax(Yp - Fs, 0)
  out_opt <- (1 - R) > opt_tol
  colnames(phi) <- colnames(gain) <- colnames(standalone) <- colnames(out_opt) <- names(fits)
  rec <- data.frame(row = seq_len(nrow(data)), actual = y, potential = pot, limiting = rm$limiting,
                    explained_gap = expl, unexplained_gap = unexpl, total_gap = total,
                    actual_pct = 100 * pmin(y, Yp) / Yp, explained_pct = 100 * expl / Yp,
                    unexplained_pct = 100 * unexpl / Yp,
                    yield_ratio = y / pot, above_boundary = y > rm$pot, extrapolated = ext,
                    stringsAsFactors = FALSE)
  rec$group <- if (!is.null(by)) { bg_check_cols(data, by); data[[by]] } else "all"
  na_row <- is.na(rm$pot)
  rec[na_row, c("potential", "explained_gap", "unexplained_gap", "explained_pct", "unexplained_pct")] <- NA
  rec <- cbind(rec, setNames(as.data.frame(phi), paste0("shap_", names(fits))))

  attribution <- do.call(rbind, lapply(split(seq_len(nrow(rec)), rec$group), function(i) {
    ex <- sum(rec$explained_gap[i], na.rm = TRUE)
    do.call(rbind, lapply(names(fits), function(v) data.frame(
      group = rec$group[i[1]], factor = v,
      pct_limiting = if (all_const) NA_real_ else 100 * mean(rec$limiting[i] == v, na.rm = TRUE),
      pct_of_explained = if (ex > 0) 100 * sum(phi[i, v], na.rm = TRUE) / ex else NA_real_,
      shapley_mean = mean(phi[i, v], na.rm = TRUE),
      mean_gain = mean(gain[i, v], na.rm = TRUE),
      standalone_gap = mean(standalone[i, v], na.rm = TRUE),
      pct_out_of_optimum = 100 * mean(out_opt[i, v], na.rm = TRUE))))
  }))
  rownames(attribution) <- NULL
  summ <- do.call(rbind, lapply(split(seq_len(nrow(rec)), rec$group), function(i)
    data.frame(group = rec$group[i[1]], n = length(i), Yp = Yp,
               actual = mean(rec$actual[i], na.rm = TRUE), potential = mean(rec$potential[i], na.rm = TRUE),
               explained_gap = mean(rec$explained_gap[i], na.rm = TRUE),
               unexplained_gap = mean(rec$unexplained_gap[i], na.rm = TRUE),
               actual_pct = mean(rec$actual_pct[i], na.rm = TRUE),
               explained_pct = mean(rec$explained_pct[i], na.rm = TRUE),
               unexplained_pct = mean(rec$unexplained_pct[i], na.rm = TRUE),
               pct_above_boundary = 100 * mean(rec$above_boundary[i], na.rm = TRUE),
               no_limiting_variable = all_const)))
  rownames(summ) <- NULL

  unc <- NULL
  Bs <- min(vapply(fs, function(f) if (is.null(f$boot)) 0L else length(f$boot$fits), integer(1)))
  if (Bs > 0L) {
    draws <- lapply(seq_len(Bs), function(b) {
      fb <- lapply(fs, function(f) f$boot$fits[[b]])
      if (any(vapply(fb, is.null, logical(1)))) return(NULL)
      fm <- vapply(fb, function(f) bg_optimum(f, 201L)$y_max, numeric(1))
      Rb <- sweep(.potential_matrix(fb, data), 2, fm, "/")
      Yb <- .ceiling_value(ceiling, y, Rb, fm, ceiling_prob, cl$tau)
      pb <- pmin(apply({ M <- Yb * Rb; M[is.na(M)] <- Inf; M }, 1, min), Yb)
      tb <- pmax(Yb - y, 0); eb <- pmin(Yb - pb, tb); ub <- pmax(pb - y, 0)
      do.call(rbind, lapply(split(seq_len(nrow(rec)), rec$group), function(i)
        data.frame(group = rec$group[i[1]], b = b, Yp = Yb,
                   explained_pct = mean(100 * eb[i] / Yb, na.rm = TRUE),
                   unexplained_pct = mean(100 * ub[i] / Yb, na.rm = TRUE),
                   actual_pct = mean(100 * pmin(y[i], Yb) / Yb, na.rm = TRUE))))
    })
    dr <- do.call(rbind, draws)
    if (!is.null(dr)) {
      unc <- do.call(rbind, lapply(split(dr, dr$group), function(d) {
        q <- function(v) quantile(v, c(0.025, 0.975), na.rm = TRUE)
        data.frame(group = d$group[1], n_boot = nrow(d), Yp_lo = q(d$Yp)[1], Yp_hi = q(d$Yp)[2],
                   explained_pct_lo = q(d$explained_pct)[1], explained_pct_hi = q(d$explained_pct)[2],
                   unexplained_pct_lo = q(d$unexplained_pct)[1], unexplained_pct_hi = q(d$unexplained_pct)[2])
      }))
      rownames(unc) <- NULL
    }
  }
  structure(list(records = rec, attribution = attribution, summary = summ, uncertainty = unc, Yp = Yp,
                 ceiling = cl, ceiling_type = ceiling, factors = names(fits),
                 response = object$response, by = by), class = "bg_gap")
}

#' @export
print.bg_gap <- function(x, ...) {
  cat("<bg_gap> ceiling: ", x$ceiling_type, "; Yp = ",
      paste(format(unname(x$Yp), digits = 4), collapse = ", "), "; factors: ",
      paste(x$factors, collapse = ", "), "\n", sep = "")
  cat("Mean actual + unexplained + explained = 100% of Yp (records above Yp are truncated).\n\n")
  s <- x$summary
  if (!is.null(x$uncertainty)) {
    u <- x$uncertainty; i <- match(s$group, u$group)
    s$explained_95CI <- sprintf("[%.1f, %.1f]", u$explained_pct_lo[i], u$explained_pct_hi[i])
    s$unexplained_95CI <- sprintf("[%.1f, %.1f]", u$unexplained_pct_lo[i], u$unexplained_pct_hi[i])
  }
  print(s, row.names = FALSE, digits = 3)
  cat("\nAttribution (Shapley shares add to 100% of the explained gap;",
      "standalone gaps overlap and are NOT additive):\n")
  print(x$attribution, row.names = FALSE, digits = 3)
  invisible(x)
}

#' Tidy yield-gap records
#' @param x A `bg_gap`.
#' @param ... Unused.
#' @return The record-level data frame.
#' @export
as.data.frame.bg_gap <- function(x, ...) x$records

#' Run the analysis separately in each stratum
#'
#' Environmental or production-system differences (for example plant vs ratoon
#' cane, or rainfed vs irrigated) change the attainable yield, so boundaries
#' should be fitted within homogeneous strata, as in Hajjarpoor et al. (2018).
#'
#' @param data A data frame.
#' @param by Stratum column.
#' @param ... Arguments passed to [bg_analysis()] (including `response` and `predictors`).
#' @param min_n Minimum number of records per stratum.
#' @return An object of class `bg_analysis_set`.
#' @export
bg_analysis_by <- function(data, by, ..., min_n = 40L) {
  bg_check_cols(data, by)
  parts <- split(data, data[[by]])
  big <- vapply(parts, nrow, integer(1)) >= min_n
  if (any(!big)) warning("Skipped strata with fewer than ", min_n, " records: ",
                         paste(names(parts)[!big], collapse = ", "), call. = FALSE)
  res <- lapply(parts[big], function(d) bg_analysis(d, ...))
  structure(list(by = by, analyses = res), class = "bg_analysis_set")
}

#' @export
print.bg_analysis_set <- function(x, ...) {
  cat("<bg_analysis_set> by ", x$by, ": ", paste(names(x$analyses), collapse = ", "), "\n", sep = "")
  for (g in names(x$analyses)) { cat("\n== ", g, " ==\n", sep = ""); print(summary(x$analyses[[g]])) }
  invisible(x)
}

#' Boundary maximum of every bootstrap replicate (NA for failed replicates), aligned by replicate.
#' @noRd
.boot_ymax <- function(f) {
  vapply(f$boot$fits, function(bf) if (is.null(bf)) NA_real_ else bg_optimum(bf, 201L)$y_max, numeric(1))
}

#' Table in the layout of Hajjarpoor et al. (2018, Table 2)
#'
#' For each variable: observed range, optimum window, percentage of farms out
#' of the optimum, potential yield (plateau of that variable's boundary) with a
#' bootstrap SE, yield gap (`Yp_j - mean actual yield`) with SE and the gap as a
#' percentage of `Yp_j`; plus an "Average" row (mean of the variable-specific
#' plateaus, as in the paper). Note the paper's own caveat: per-variable gaps
#' describe the production situation and are not additive.
#'
#' @param object A `bg_analysis` or `bg_analysis_set`.
#' @param opt_tol Fraction below the boundary maximum defining "out of optimum".
#' @return A data frame.
#' @export
bg_table2 <- function(object, opt_tol = 0.01) {
  if (inherits(object, "bg_analysis_set")) {
    return(do.call(rbind, lapply(names(object$analyses), function(g)
      cbind(group = g, bg_table2(object$analyses[[g]], opt_tol)))))
  }
  y <- object$data[[object$response]]; ya <- mean(y, na.rm = TRUE)
  fs <- object$factors
  rows <- lapply(fs, function(f) {
    ft <- f$best$fit; o <- bg_optimum(ft)
    x <- object$data[[f$predictor]]
    sdv <- if (is.null(f$boot)) NA_real_ else sd(.boot_ymax(f), na.rm = TRUE)
    data.frame(variable = f$predictor, model = ft$model, min = min(x, na.rm = TRUE), max = max(x, na.rm = TRUE),
               opt_lower = o$x_lower, opt_upper = o$x_upper,
               farms_out_pct = 100 * mean(predict(ft, x) < (1 - opt_tol) * o$y_max, na.rm = TRUE),
               Yp = o$y_max, Yp_se = sdv, Yg = o$y_max - ya, Yg_se = sdv,
               gap_pct = 100 * (o$y_max - ya) / o$y_max, row.names = NULL)
  })
  tb <- do.call(rbind, rows)
  tb_all <- tb
  tb <- tb[tb$model != "constant", ]
  if (!nrow(tb)) tb <- tb_all   # no variable shows a pattern: the horizontal lines are the potential (Eq. 1)
  b <- lapply(fs, function(f) if (is.null(f$boot)) NULL else .boot_ymax(f))
  se_avg <- NA_real_
  if (all(!vapply(b, is.null, logical(1))) && length(unique(lengths(b))) == 1L) {
    m <- do.call(cbind, b[tb$variable]); if (is.null(dim(m))) m <- matrix(m, ncol = 1L)
    se_avg <- sd(rowMeans(m), na.rm = TRUE)
  }
  avg <- data.frame(variable = "Average", model = "", min = NA, max = NA, opt_lower = NA, opt_upper = NA,
                    farms_out_pct = mean(tb$farms_out_pct), Yp = mean(tb$Yp), Yp_se = se_avg,
                    Yg = mean(tb$Yp) - ya, Yg_se = se_avg, gap_pct = 100 * (mean(tb$Yp) - ya) / mean(tb$Yp))
  rbind(tb, avg)
}

#' Sensitivity of the gap decomposition to the choice of ceiling
#'
#' Recomputes the decomposition with every ceiling type so that the
#' dependence on the (unavoidably uncertain) attainable yield is explicit.
#'
#' @param object A `bg_analysis` or `bg_analysis_set`.
#' @param ... Passed to [bg_gap()].
#' @return A data frame: group, ceiling type, `Yp` and mean percentages of
#'   actual, unexplained and explained yield (each row sums to 100).
#' @export
bg_gap_sensitivity <- function(object, ...) {
  types <- c("mean", "joint", "median", "observed", "quantile")
  do.call(rbind, lapply(types, function(t) {
    g <- bg_gap(object, ceiling = t, ...)
    s <- g$summary
    data.frame(ceiling = t, group = s$group, Yp = s$Yp, actual_pct = s$actual_pct,
               unexplained_pct = s$unexplained_pct, explained_pct = s$explained_pct)
  }))
}
