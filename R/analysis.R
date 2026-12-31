# Internal pipeline pieces ---------------------------------------------------

#' Fit every candidate boundary function to a set of boundary points.
#' @noRd
.fit_all_models <- function(pts, models, fit_args) {
  out <- lapply(models, function(m) {
    tryCatch(do.call(bg_fit_model, c(list(x = pts$points$x, y = pts$points$y, w = pts$points$w,
                                          model = m, loss = pts$loss, tau = pts$tau %||% 0.95,
                                          dist = pts$dist %||% "half_normal"), fit_args)),
             error = function(e) NULL)
  })
  names(out) <- models
  out
}

#' Held-out metrics of a fitted boundary: check loss, coverage, bias and RMSE.
#' @noRd
.metrics <- function(fit, x, y, tau_eval) {
  f <- predict(fit, x); r <- y - f
  c(check = mean(rho_tau(r, tau_eval)), coverage = mean(y <= f), bias = mean(f - y),
    rmse = sqrt(mean(r^2)))
}

#' Pipeline-level cross-validation for one predictor.
#' @noRd
.cv_factor <- function(x, y, spec, models, bin_args, fit_args, k, repeats, tau_eval, seed, cluster = NULL) {
  n <- length(x)
  set.seed(seed)
  rows <- list()
  for (rep in seq_len(repeats)) {
    fold <- .make_folds(n, k, cluster)
    for (f in seq_len(max(fold))) {
      tr <- fold != f
      pts <- tryCatch(do.call(.boundary_xy, c(list(x = x[tr], y = y[tr], spec = spec), bin_args)),
                      error = function(e) NULL)
      if (is.null(pts)) next
      fits <- .fit_all_models(pts, models, fit_args)
      for (m in models) if (!is.null(fits[[m]])) {
        mt <- .metrics(fits[[m]], x[!tr], y[!tr], tau_eval)
        rows[[length(rows) + 1L]] <- data.frame(model = m, rep = rep, fold = f,
                                                score = mt[["check"]], coverage = mt[["coverage"]])
      }
    }
  }
  do.call(rbind, rows)
}

#' Choose a model by cross-validated score, optionally with the one-standard-error rule.
#' @noRd
.pick_best <- function(perf, one_se = TRUE) {
  ok <- perf[is.finite(perf$cv_score), , drop = FALSE]
  if (!nrow(ok)) return(NA_character_)
  b <- ok[which.min(ok$cv_score), ]
  if (!one_se) return(b$model)
  cand <- ok[ok$cv_score <= b$cv_score + b$cv_se, , drop = FALSE]
  cand <- cand[order(cand$k, cand$cv_score), ]
  cand$model[1]
}

#' Resampling weights shared by all variables (paired bootstrap replicates).
#'
#' Each element is a vector of counts (how many times every record enters the
#' replicate). With `cluster`, whole clusters (for example fields observed in
#' several seasons) are resampled and every record of a drawn cluster enters
#' with the cluster's multiplicity.
#' @noRd
.boot_counts <- function(n, cluster, B, seed) {
  set.seed(seed)
  if (is.null(cluster)) return(lapply(seq_len(B), function(b) tabulate(sample.int(n, n, TRUE), n)))
  cl <- as.character(cluster); u <- unique(cl); m <- match(cl, u)
  lapply(seq_len(B), function(b) tabulate(sample.int(length(u), length(u), TRUE), length(u))[m])
}

#' Cross-validation fold labels; whole clusters are kept in one fold.
#' @noRd
.make_folds <- function(n, k, cluster = NULL) {
  if (is.null(cluster)) return(sample(rep_len(seq_len(k), n)))
  u <- unique(as.character(cluster)); k <- min(k, length(u))
  f <- sample(rep_len(seq_len(k), length(u)))
  f[match(as.character(cluster), u)]
}

#' Bootstrap the whole pipeline for the chosen model of one predictor.
#' @noRd
.bootstrap_factor <- function(x, y, spec, model, bin_args, fit_args, counts, cores, grid) {
  B <- length(counts)
  idx <- lapply(counts, function(w) rep.int(seq_along(w), w))
  one <- function(i) {
    pts <- tryCatch(do.call(.boundary_xy, c(list(x = x[i], y = y[i], spec = spec), bin_args)),
                    error = function(e) NULL)
    if (is.null(pts)) return(NULL)
    tryCatch(do.call(bg_fit_model, c(list(x = pts$points$x, y = pts$points$y, w = pts$points$w,
                                          model = model, loss = pts$loss, tau = pts$tau %||% 0.95,
                                          dist = pts$dist %||% "half_normal"), fit_args)),
             error = function(e) NULL)
  }
  fits <- if (cores > 1L && .Platform$OS.type != "windows") parallel::mclapply(idx, one, mc.cores = cores)
          else lapply(idx, one)
  okf <- !vapply(fits, is.null, logical(1))
  curves <- t(vapply(fits[okf], function(f) predict(f, grid), numeric(length(grid))))
  opt <- t(vapply(fits[okf], function(f) unlist(bg_optimum(f, 201L)), numeric(3)))
  kn <- do.call(rbind, lapply(fits[okf], function(f) c(f$knots, rep(NA_real_, 2L - length(f$knots)))))
  list(B = B, n_ok = sum(okf), fits = fits, grid = grid, curves = curves, optimum = opt, knots = kn,
       ci = list(lo = apply(curves, 2, quantile, 0.025, na.rm = TRUE),
                 hi = apply(curves, 2, quantile, 0.975, na.rm = TRUE)))
}

#' Boundary line analysis of several explanatory variables
#'
#' Runs the complete protocol for each predictor: outlier flagging, binning,
#' boundary-point selection, fitting of all candidate boundary functions,
#' pipeline-level cross-validation, model choice, bootstrap uncertainty and a
#' sensitivity analysis to outliers.
#'
#' **Model choice.** Cross-validation repeats the *entire* pipeline (binning,
#' point selection, fitting) on training folds and scores the fitted boundary
#' on held-out raw observations with the check (pinball) loss at `eval_tau`.
#' The simplest model within one standard error of the best is chosen
#' (`one_se = TRUE`). Scoring on raw data avoids the pitfalls of information
#' criteria computed on a handful of selected boundary points. The first entry
#' of `methods` is the primary method used for selection and bootstrap; the
#' others are reported as sensitivity analyses.
#'
#' **Bootstrap.** Rows (or clusters, see `cluster`) are resampled and the whole
#' pipeline is rerun for the selected model and primary method (conditional on
#' model choice). The same resamples are used for every variable, so replicates
#' are paired across variables and the ceiling, gap and pairwise tests stay
#' coherent.
#'
#' @param data A data frame (see [bg_preprocess()]).
#' @param response Yield column.
#' @param predictors Explanatory columns.
#' @param methods Boundary methods, see [bg_boundary_points()].
#' @param models Candidate functions, see [bg_models()].
#' @param screening List passed to [bg_screen()] (e.g. `list(threshold = 0.3)`),
#'   or `FALSE` to analyse every predictor.
#' @param outliers List passed to [bg_outliers()] or `FALSE`.
#' @param outlier_action `"flag"` (keep) or `"exclude"` flagged records from boundary selection.
#' @param n_bins,bin_method,min_points,x_at,weights Binning and point controls.
#' @param n_grid,min_seg_frac,min_seg_points Knot search controls, see [bg_fit_model()].
#' @param cv List with `k` folds and `repeats`.
#' @param one_se Apply the one-standard-error parsimony rule.
#' @param eval_tau Quantile used to score boundaries (default: tau of the primary method, or 0.95).
#' @param boot List with `B` (replicates; 0 disables) and `cores`.
#' @param sensitivity Compare the chosen fit with and without flagged outliers.
#' @param cluster Optional name of a column identifying clusters, typically the
#'   field when the same field appears in several seasons or rows. The bootstrap then
#'   resamples whole clusters and cross-validation keeps every cluster in a single
#'   fold, so repeated measurements do not make the intervals too narrow or leak
#'   information into the held-out fold.
#' @param seed Random seed.
#' @param verbose Print progress.
#' @return An object of class `bg_analysis`.
#' @export
#' @examples
#' \donttest{
#' d <- bg_simulate(300, seed = 1)
#' a <- bg_analysis(d, "yield", c("nitrogen", "sowing_delay"),
#'                  cv = list(k = 4, repeats = 1), boot = list(B = 30))
#' summary(a)
#' }
bg_analysis <- function(data, response, predictors,
                        methods = c("quantile_95", "max", "quantreg_95"),
                        models = bg_models(),
                        screening = list(), outliers = list(),
                        outlier_action = c("flag", "exclude"),
                        n_bins = 10L, bin_method = "quantile", min_points = 5L,
                        x_at = "mean", weights = "none",
                        n_grid = 25L, min_seg_frac = 0.1, min_seg_points = 2L,
                        cv = list(k = 5L, repeats = 2L), one_se = TRUE, eval_tau = NULL,
                        boot = list(B = 200L, cores = 1L), sensitivity = TRUE,
                        cluster = NULL, seed = 123L, verbose = interactive()) {
  outlier_action <- match.arg(outlier_action)
  bg_check_cols(data, c(response, predictors, cluster))
  specs <- lapply(methods, bg_parse_method)
  names(specs) <- vapply(specs, `[[`, "", "id")
  primary <- specs[[1L]]
  eval_tau <- eval_tau %||% (if (is.na(primary$tau)) 0.95 else primary$tau)
  cv <- utils::modifyList(list(k = 5L, repeats = 2L), cv)
  boot <- utils::modifyList(list(B = 200L, cores = 1L), boot)
  fit_args <- list(n_grid = n_grid, min_seg_frac = min_seg_frac, min_seg_points = min_seg_points)
  bin_args <- list(n_bins = n_bins, bin_method = bin_method, min_points = min_points,
                   x_at = x_at, weights = weights)
  say <- function(...) if (verbose) message(...)

  scr <- NULL
  if (!isFALSE(screening)) {
    scr <- do.call(bg_screen, c(list(data = data, response = response, predictors = predictors), screening))
    used <- scr$predictor[scr$selected]
    if (!length(used)) bg_stop("No predictor passed screening; relax `screening` or set `screening = FALSE`.")
  } else used <- predictors

  cl_all <- if (is.null(cluster)) NULL else data[[cluster]]
  counts_all <- if (boot$B > 0) .boot_counts(nrow(data), cl_all, boot$B, seed + 1000L) else NULL
  factors <- list()
  for (j in seq_along(used)) {
    v <- used[j]
    say("[", j, "/", length(used), "] ", v)
    x <- data[[v]]; y <- data[[response]]
    ok <- is.finite(x) & is.finite(y)
    of <- if (isFALSE(outliers)) NULL else
      do.call(bg_outliers, c(list(data = data, response = response, predictor = v), outliers))
    flag <- if (is.null(of)) rep(FALSE, nrow(data)) else of$outlier & ok
    keep <- ok & !(outlier_action == "exclude" & flag)
    xk <- x[keep]; yk <- y[keep]
    if (length(xk) < 3L * min_points) bg_stop("Too few records for '", v, "' (", length(xk), ").")

    fits <- list(); points <- list()
    for (s in specs) {
      p <- do.call(.boundary_xy, c(list(x = xk, y = yk, spec = s), bin_args))
      points[[s$id]] <- p
      fits[[s$id]] <- .fit_all_models(p, models, fit_args)
    }
    # Cross-validation for every method x model.
    cvs <- list(); perf <- list()
    for (s in specs) {
      cvr <- .cv_factor(xk, yk, s, models, bin_args, fit_args, cv$k, cv$repeats, eval_tau, seed + j,
                        cluster = if (is.null(cl_all)) NULL else cl_all[keep])
      cvr$method <- s$id; cvs[[s$id]] <- cvr
      agg <- do.call(rbind, lapply(models, function(m) {
        r <- cvr[cvr$model == m, ]
        f <- fits[[s$id]][[m]]
        data.frame(method = s$id, model = m,
                   cv_score = if (nrow(r)) mean(r$score) else NA_real_,
                   cv_se = if (nrow(r) > 1) sd(r$score) / sqrt(nrow(r)) else NA_real_,
                   cv_coverage = if (nrow(r)) mean(r$coverage) else NA_real_,
                   k = if (is.null(f)) NA_integer_ else f$k,
                   fit_ok = !is.null(f), stringsAsFactors = FALSE)
      }))
      perf[[s$id]] <- agg
    }
    perf <- do.call(rbind, perf); rownames(perf) <- NULL
    pp <- perf[perf$method == primary$id, ]
    best_model <- .pick_best(pp, one_se)
    if (is.na(best_model)) bg_stop("No candidate model could be fitted for '", v, "'.")
    perf$chosen <- perf$method == primary$id & perf$model == best_model
    bfit <- fits[[primary$id]][[best_model]]

    # Bootstrap of the chosen model and primary method.
    grid <- seq(bfit$x0, bfit$xmax, length.out = 120L)
    bt <- NULL
    if (boot$B > 0) bt <- .bootstrap_factor(xk, yk, primary, best_model, bin_args, fit_args,
                                            lapply(counts_all, function(w) w[keep]), boot$cores, grid)
    # Sensitivity of the chosen fit to flagged outliers.
    sens <- NULL
    if (sensitivity && !isFALSE(outliers) && any(flag)) {
      alt <- function(sel) {
        p <- do.call(.boundary_xy, c(list(x = x[sel], y = y[sel], spec = primary), bin_args))
        f <- tryCatch(do.call(bg_fit_model, c(list(x = p$points$x, y = p$points$y, w = p$points$w,
                                                   model = best_model, loss = p$loss, tau = p$tau %||% 0.95,
                                                   dist = p$dist %||% "half_normal"), fit_args)),
                      error = function(e) NULL)
        if (is.null(f)) return(NULL)
        o <- bg_optimum(f); c(y_max = o$y_max, x_lower = o$x_lower, x_upper = o$x_upper, knots = f$knots)
      }
      a1 <- alt(ok); a2 <- alt(ok & !flag)
      if (!is.null(a1) && !is.null(a2)) {
        nm <- union(names(a1), names(a2))
        sens <- data.frame(parameter = nm, with_outliers = a1[nm], without_outliers = a2[nm], row.names = NULL)
        sens$change_pct <- 100 * (sens$without_outliers - sens$with_outliers) / abs(sens$with_outliers)
        sens$n_flagged <- sum(flag)
      }
    }
    factors[[v]] <- structure(list(
      predictor = v, n = length(xk), x_range = range(xk), flags = flag, outlier_info = of,
      bins = points[[primary$id]]$bins, points = points, fits = fits, perf = perf, cv = do.call(rbind, cvs),
      best = list(method = primary$id, model = best_model, fit = bfit), boot = bt, sensitivity = sens,
      keep = keep), class = "bg_factor")
  }
  structure(list(call = match.call(), response = response, predictors = used, all_predictors = predictors,
                 data = data, screen = scr, factors = factors, primary = primary$id,
                 methods = names(specs), models = models, eval_tau = eval_tau, one_se = one_se, seed = seed,
                 settings = list(n_bins = n_bins, bin_method = bin_method, min_points = min_points,
                                 cv = cv, boot = boot, outlier_action = outlier_action, cluster = cluster),
                 version = as.character(utils::packageVersion("boundarygap"))),
            class = "bg_analysis")
}

#' Coefficients of the chosen boundary functions
#' @param object A `bg_analysis`.
#' @param ... Unused.
#' @return A data frame with one row per predictor: model, parameters, knots,
#'   boundary maximum and its location, bootstrap 95\% intervals when available.
#' @export
bg_coef <- function(object, ...) {
  rows <- lapply(object$factors, function(f) {
    b <- f$best$fit; o <- bg_optimum(b)
    ci <- function(i) if (is.null(f$boot)) c(NA_real_, NA_real_) else
      quantile(f$boot$optimum[, i], c(0.025, 0.975), na.rm = TRUE)
    kn <- function(i) if (length(b$knots) >= i) b$knots[i] else NA_real_
    kci <- function(i) if (is.null(f$boot) || length(b$knots) < i) c(NA_real_, NA_real_) else
      quantile(f$boot$knots[, i], c(0.025, 0.975), na.rm = TRUE)
    data.frame(predictor = f$predictor, model = b$model, method = f$best$method,
               a = b$a, knot1 = kn(1), knot1_lo = kci(1)[1], knot1_hi = kci(1)[2],
               knot2 = kn(2), knot2_lo = kci(2)[1], knot2_hi = kci(2)[2],
               y_max = o$y_max, y_max_lo = ci(3)[1], y_max_hi = ci(3)[2],
               x_opt_lower = o$x_lower, x_opt_upper = o$x_upper,
               cv_score = f$perf$cv_score[f$perf$chosen], row.names = NULL)
  })
  do.call(rbind, rows)
}

#' @export
summary.bg_analysis <- function(object, ...) {
  out <- bg_coef(object)
  structure(list(table = out, analysis = object), class = "summary.bg_analysis")
}

#' @export
print.summary.bg_analysis <- function(x, ...) {
  a <- x$analysis
  cat("Boundary line analysis  (boundarygap ", a$version, ")\n", sep = "")
  cat("Response: ", a$response, " | primary method: ", a$primary, " | eval tau: ", a$eval_tau, "\n", sep = "")
  t <- x$table
  fm <- function(v) ifelse(is.na(v), "", format(round(v, 3), nsmall = 0))
  show <- data.frame(predictor = t$predictor, model = t$model,
                     knots = ifelse(is.na(t$knot1), "", paste0(fm(t$knot1), ifelse(is.na(t$knot2), "", paste0(" ; ", fm(t$knot2))))),
                     y_max = fm(t$y_max),
                     y_max_95CI = ifelse(is.na(t$y_max_lo), "", paste0("[", fm(t$y_max_lo), ", ", fm(t$y_max_hi), "]")),
                     optimum_x = ifelse(abs(t$x_opt_upper - t$x_opt_lower) < 1e-6 * max(1, abs(t$x_opt_upper)),
                                        fm(t$x_opt_lower), paste0(fm(t$x_opt_lower), " - ", fm(t$x_opt_upper))),
                     cv_score = fm(t$cv_score))
  print(show, row.names = FALSE)
  invisible(x)
}

#' @export
print.bg_analysis <- function(x, ...) {
  cat("<bg_analysis> ", length(x$factors), " predictor(s) of ", length(x$all_predictors),
      " analysed; n = ", nrow(x$data), "\n", sep = "")
  print(summary(x))
  invisible(x)
}

#' Compare boundary methods and candidate models
#' @param object A `bg_analysis`.
#' @param predictor Optional predictor name.
#' @return Data frame of cross-validated scores (check loss at `eval_tau`,
#'   its standard error, coverage of held-out data and number of parameters).
#' @export
bg_compare <- function(object, predictor = NULL) {
  out <- do.call(rbind, lapply(object$factors, function(f) cbind(predictor = f$predictor, f$perf)))
  if (!is.null(predictor)) out <- out[out$predictor == predictor, ]
  rownames(out) <- NULL
  out
}
