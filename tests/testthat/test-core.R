test_that("models are recovered on noiseless boundaries", {
  x <- seq(0, 100, length.out = 60)
  y <- pmin(2 + 0.08 * x, 8)
  f <- bg_fit_model(x, y, model = "increasing_constant", loss = "ls")
  expect_equal(f$knots, 75, tolerance = 0.02)
  expect_equal(max(abs(predict(f, x) - y)), 0, tolerance = 1e-6)
  y3 <- ifelse(x < 30, 2 + 0.2 * x, ifelse(x <= 60, 8, 8 - 0.1 * (x - 60)))
  f3 <- bg_fit_model(x, y3, model = "three_segment", loss = "ls")
  expect_equal(f3$knots, c(30, 60), tolerance = 0.03)
})

test_that("shape constraints hold for all models", {
  set.seed(1)
  x <- runif(80, 0, 100); y <- 5 + 0.02 * x + rnorm(80, 0, 0.4)
  for (m in bg_models()) {
    f <- bg_fit_model(x, y, model = m, loss = "quantile", tau = 0.9)
    sg <- .model_specs[[m]]$sign
    cons <- which(!is.na(sg) & sg != 0)
    if (length(cons)) expect_true(all(f$slopes[cons] * sg[cons] >= -1e-8), info = m)
    zero <- which(!is.na(sg) & sg == 0)
    if (length(zero)) expect_true(all(abs(f$slopes[zero]) < 1e-10), info = m)
  }
})

test_that("continuity at knots", {
  set.seed(2); x <- runif(100); y <- pmin(1 + 4 * x, 3) - rexp(100, 5)
  f <- bg_fit_model(x, y, model = "increasing_decreasing", loss = "quantile", tau = 0.95)
  k <- f$knots; e <- 1e-7
  expect_equal(predict(f, k - e), predict(f, k + e), tolerance = 1e-4)
})

test_that("quantile boundary has nominal coverage", {
  set.seed(3); x <- runif(2000); y <- pmin(2 + 6 * x, 6) * (1 - rbeta(2000, 1, 5))
  f <- bg_fit_model(x, y, model = "increasing_constant", loss = "quantile", tau = 0.95)
  expect_equal(mean(y <= predict(f, x)), 0.95, tolerance = 0.02)
  e <- bg_fit_model(x, y, model = "increasing_constant", loss = "envelope")
  expect_true(all(y <= predict(e, x) + 1e-6))
})

test_that("binning merges sparse classes and handles discrete x", {
  set.seed(4)
  b <- bg_bin(rexp(300), n_bins = 10, min_points = 20)
  expect_true(all(b$table$n >= 20))
  d <- bg_bin(sample(0:5, 200, TRUE), n_bins = 10)
  expect_true(d$discrete); expect_equal(nrow(d$table), 6)
})

test_that("boundary point methods return points on or below the data max", {
  d <- bg_simulate(300, seed = 5)
  for (m in c("max", "quantile_95", "quantile_99", "upper_envelope", "local_maxima", "quantreg_95", "envelope_lp")) {
    p <- bg_boundary_points(d, "yield", "nitrogen", m)
    expect_s3_class(p, "bg_points"); expect_true(all(p$points$y <= max(d$yield) + 1e-9))
  }
  expect_error(bg_boundary_points(d, "yield", "nitrogen", "bogus"))
})

test_that("validation and preprocessing work", {
  d <- bg_simulate(100, seed = 6); d$yield[1] <- NA; d <- rbind(d, d[2, ])
  v <- bg_validate(d, "yield", c("nitrogen", "irrigations"), id = "farm_id", year = "year")
  expect_true(any(v$check == "duplicates"))
  p <- bg_preprocess(d, "yield", c("nitrogen"), id = "farm_id", year = "year",
                     yield_unit_from = "t/ha", yield_unit_to = "kg/ha")
  expect_equal(nrow(p$data), 99); expect_gt(max(p$data$yield), 1000)
  expect_equal(bg_sample_size(Inf), 385L)
})

test_that("full pipeline: common ceiling, additive decomposition, percentages sum to 100", {
  d <- bg_simulate(700, seed = 7)
  a <- bg_analysis(d, "yield", c("nitrogen", "irrigations", "sowing_delay"), screening = FALSE,
                   models = c("constant", "linear", "increasing_constant", "three_segment"),
                   cv = list(k = 3, repeats = 1), boot = list(B = 15), verbose = FALSE)
  expect_s3_class(a, "bg_analysis")
  co <- bg_coef(a)
  expect_equal(co$model[co$predictor == "nitrogen"], "increasing_constant")
  for (ct in c("joint", "mean", "observed")) {
    g <- bg_gap(a, ceiling = ct)
    r <- g$records
    expect_equal(r$actual_pct + r$explained_pct + r$unexplained_pct, rep(100, nrow(r)), tolerance = 1e-8)
    expect_true(all(r$explained_gap >= -1e-9 & r$unexplained_gap >= -1e-9, na.rm = TRUE))
    sh <- as.matrix(r[, grep("^shap_", names(r))])
    expect_equal(rowSums(sh), r$explained_gap, tolerance = 1e-8)
    expect_equal(sum(g$attribution$pct_of_explained), 100, tolerance = 1e-6)
  }
  cl <- bg_ceiling(a)
  expect_true(cl$Yp > 0 && all(cl$table$ymax > 0))
  t2 <- bg_table2(a); expect_equal(t2$variable[nrow(t2)], "Average")
  expect_s3_class(plot_factor(a, "nitrogen"), "ggplot")
  expect_s3_class(plot_gap(bg_gap(a)), "ggplot")
  expect_s3_class(plot_ceiling(bg_gap(a)), "ggplot")
})

test_that("stratified analysis works", {
  d <- bg_simulate(600, seed = 8)
  s <- bg_analysis_by(d, "zone", response = "yield", predictors = c("nitrogen", "irrigations"),
                      screening = FALSE, models = c("constant", "increasing_constant"),
                      cv = list(k = 3, repeats = 1), boot = list(B = 10), verbose = FALSE)
  expect_s3_class(s, "bg_analysis_set")
  g <- bg_gap(s)
  expect_equal(sort(unique(g$records$group)), sort(names(s$analyses)))
})

test_that("optimal ranges and lost area are coherent", {
  d <- bg_simulate(600, seed = 9)
  a <- bg_analysis(d, "yield", c("nitrogen", "irrigations"), screening = FALSE,
                   models = c("constant", "increasing_constant"),
                   cv = list(k = 3, repeats = 1), boot = list(B = 12), verbose = FALSE)
  r <- bg_optimal_ranges(a)
  expect_equal(unname(rowSums(r$table[, c("pct_below", "pct_within", "pct_above")])), rep(100, nrow(r$table)), tolerance = 1e-8)
  expect_true(all(r$table$type[r$table$model == "increasing_constant"] == "minimum threshold"))
  l <- bg_lost_area(a)
  expect_true(all(l$table$lost_area_pct >= 0 & l$table$lost_area_pct <= 100))
  expect_true(all(l$table$mean_loss_pct >= 0))
  expect_s3_class(plot_ranges(r), "ggplot")
  expect_s3_class(plot_lost_area(l), "ggplot")
  expect_s3_class(plot_lost_area(l, "rank"), "ggplot")
})

test_that("frontier boundary recovers plateau, knot and noise scales", {
  set.seed(11); x <- runif(500, 0, 100)
  y <- pmin(2 + 0.08 * x, 8) - abs(rnorm(500, 0, 0.8)) + rnorm(500, 0, 0.1)
  f <- bg_fit_frontier(x, y, "increasing_constant")
  expect_equal(bg_optimum(f)$y_max, 8, tolerance = 0.05)
  expect_equal(f$knots, 75, tolerance = 0.06)
  expect_equal(f$sigma_u, 0.8, tolerance = 0.2)
  g <- bg_fit_frontier(x, y, "constant")
  expect_true(g$aic > f$aic + 50)
  e <- bg_fit_frontier(x, y, "increasing_constant", dist = "exponential")
  expect_s3_class(e, "bg_fit")
  expect_s3_class(bg_boundary_points(bg_simulate(200, seed = 2), "yield", "nitrogen", "frontier"), "bg_points")
})

test_that("frontier works as an analysis method", {
  d <- bg_simulate(400, seed = 12)
  a <- bg_analysis(d, "yield", "nitrogen", screening = FALSE, methods = c("frontier", "quantile_95"),
                   models = c("constant", "increasing_constant"), cv = list(k = 3, repeats = 1),
                   boot = list(B = 0), verbose = FALSE)
  expect_equal(a$factors$nitrogen$best$method, "frontier")
})

test_that("base64 encoder matches reference", {
  expect_equal(.b64(charToRaw("Man")), "TWFu"); expect_equal(.b64(charToRaw("Ma")), "TWE=")
  expect_equal(.b64(charToRaw("M")), "TQ==")
})

test_that("report is written in both languages", {
  d <- bg_simulate(400, seed = 13)
  a <- bg_analysis(d, "yield", c("nitrogen", "irrigations"), screening = FALSE,
                   models = c("constant", "increasing_constant"), cv = list(k = 3, repeats = 1),
                   boot = list(B = 8), verbose = FALSE)
  for (lg in c("en", "fa")) {
    f <- tempfile(fileext = ".html")
    bg_report(a, f, lang = lg)
    h <- paste(readLines(f, warn = FALSE, encoding = "UTF-8"), collapse = "\n")
    expect_true(grepl("data:image/png;base64,", h, fixed = TRUE))
    expect_equal(lengths(regmatches(h, gregexpr("<section>", h))), 15)
    expect_false(grepl('class="warn"', h, fixed = TRUE))
    expect_false(grepl("<U+", h, fixed = TRUE))
    if (lg == "fa") expect_true(grepl("\u062f\u0627\u062f\u0647", h, fixed = TRUE))
  }
})

test_that("pairwise ceiling test and scenarios are coherent", {
  d <- bg_simulate(700, seed = 14)
  a <- bg_analysis(d, "yield", c("nitrogen", "irrigations", "sowing_delay"), screening = FALSE,
                   models = c("constant", "increasing_constant", "three_segment"),
                   cv = list(k = 3, repeats = 1), boot = list(B = 25), verbose = FALSE)
  pt <- bg_pairwise_ceiling_test(a)
  nf <- sum(vapply(a$factors, function(f) f$best$model != "constant", logical(1)))
  expect_equal(nrow(pt), choose(nf, 2))
  expect_true(all(pt$p >= 0 & pt$p <= 1 & pt$p_adj >= pt$p - 1e-12))
  sc <- bg_scenario(a)
  expect_true(all(sc$gains$potential_gain >= -1e-9, na.rm = TRUE))
  expect_equal(sum(sc$summary$pct_priority, na.rm = TRUE) + mean(sc$farms$priority == "none") * 100, 100, tolerance = 1e-8)
  expect_true(all(sc$summary$mean_potential_gain[sc$summary$factor != "(all optimised)"] <=
                  sc$summary$mean_potential_gain[sc$summary$factor == "(all optimised)"] + 1e-8))
  sc2 <- bg_scenario(a, values = list(nitrogen = 50))
  expect_s3_class(plot_scenario(sc), "ggplot"); expect_s3_class(plot_scenario(sc, "priority"), "ggplot")
  expect_s3_class(plot_scenario(sc, "distribution"), "ggplot"); expect_s3_class(plot_pairwise(pt), "ggplot")
})

test_that("interaction diagnostics are well formed", {
  d <- bg_simulate(700, seed = 15)
  a <- bg_analysis(d, "yield", c("nitrogen", "irrigations", "sowing_delay"), screening = FALSE,
                   models = c("constant", "increasing_constant", "three_segment"),
                   cv = list(k = 3, repeats = 1), boot = list(B = 0), verbose = FALSE)
  ia <- bg_interactions(a, B = 15)
  nf <- sum(vapply(a$factors, function(f) f$best$model != "constant", logical(1)))
  expect_equal(nrow(ia$shift), nf * (nf - 1))
  expect_equal(nrow(ia$colimit), choose(nf, 2))
  expect_true(all(ia$shift$p >= 0 & ia$shift$p <= 1, na.rm = TRUE))
  expect_true(all(abs(ia$cor) <= 1 + 1e-12))
  for (w in c("shift", "cor", "colimit")) expect_s3_class(plot_interactions(ia, w), "ggplot")
  expect_s3_class(plot_interaction(a, "nitrogen", "irrigations"), "ggplot")
})

test_that("seasons: stacking, per-season analysis, trend and reference comparison", {
  a <- bg_simulate(400, seed = 21); b <- bg_simulate(400, seed = 22); b$yield <- b$yield * 0.8
  d <- bg_stack_years(`2021` = a, `2022` = b)
  expect_equal(sort(unique(d$year)), c("2021", "2022"))
  s <- bg_by_year(d, "year", strata = "zone", response = "yield", predictors = c("nitrogen", "irrigations"),
                  screening = FALSE, models = c("constant", "increasing_constant"),
                  cv = list(k = 3, repeats = 1), boot = list(B = 8), verbose = FALSE, min_points = 6)
  expect_s3_class(s, "bg_analysis_year")
  tr <- bg_gap_trend(s)
  expect_equal(nrow(tr$summary), nrow(s$info))
  expect_equal(unname(rowSums(tr$summary[, c("actual_pct", "explained_pct", "unexplained_pct")])), rep(100, nrow(tr$summary)), tolerance = 1e-6)
  pc <- bg_compare_potential(s, reference = c(11, 12))
  expect_equal(nrow(pc), nrow(s$info)); expect_true(all(nzchar(pc$status)))
  for (w in c("composition", "ceiling", "attribution")) expect_s3_class(plot_gap_trend(tr, w), "ggplot")
  expect_s3_class(plot_potential_ladder(pc), "ggplot")
})

test_that("gap works when every boundary is constant", {
  d <- bg_simulate(300, seed = 23)
  a <- bg_analysis(d, "yield", "noise_var", screening = FALSE, models = "constant",
                   cv = list(k = 3, repeats = 1), boot = list(B = 0), verbose = FALSE)
  g <- bg_gap(a)
  expect_equal(g$summary$explained_pct, 0)
  expect_true(g$summary$no_limiting_variable)
})

test_that("tidiers and the gap map work", {
  skip_if_not_installed("generics")
  d <- bg_simulate(400, seed = 31); d$lon <- stats::runif(400, 54, 56); d$lat <- stats::runif(400, 36, 38)
  a <- bg_analysis(d, "yield", c("nitrogen", "irrigations"), screening = FALSE,
                   models = c("constant", "increasing_constant"), cv = list(k = 3, repeats = 1),
                   boot = list(B = 0), verbose = FALSE)
  expect_equal(nrow(generics::tidy(a)), 2L)
  expect_equal(nrow(generics::glance(a)), 1L)
  g <- bg_gap(a)
  expect_true(is.data.frame(generics::tidy(g)) && is.data.frame(generics::glance(g)))
  f <- a$factors$nitrogen$best$fit
  expect_equal(nrow(generics::tidy(f)), 1L); expect_equal(nrow(generics::glance(f)), 1L)
  for (w in c("unexplained", "explained", "total", "limiting"))
    expect_s3_class(bg_map_gap(a, "lon", "lat", which = w), "ggplot")
})

test_that("the bundled data sets are intact and usable", {
  sc <- boundarygap::sugarcane
  expect_equal(dim(sc), c(732L, 9L)); expect_false(anyNA(sc))
  expect_equal(sort(unique(sc$Season)), c("2021-2022", "2022-2023"))
  expect_equal(sort(unique(sc$Crop_type)), c("Plant Cane", "Ratoon Cane"))
  expect_false("field_id" %in% names(sc))
  sim <- boundarygap::sugarcane_sim
  expect_equal(dim(sim), c(1500L, 7L)); expect_false(anyNA(sim))
  expect_equal(as.integer(table(sim$Year)), c(500L, 500L, 500L))
  for (f in c("sugarcane.csv", "sugarcane_sim.csv")) {
    csv <- system.file("extdata", f, package = "boundarygap")
    expect_true(nzchar(csv))
  }
  expect_equal(nrow(utils::read.csv(system.file("extdata", "sugarcane.csv", package = "boundarygap"))), 732L)
  a <- bg_analysis(sim, "Sugarcane_Yield_t_ha", "Soil_Available_K_mg_kg", screening = FALSE,
                   models = c("constant", "increasing_constant"), cv = list(k = 3, repeats = 1),
                   boot = list(B = 0), verbose = FALSE)
  expect_s3_class(a, "bg_analysis")
  pl <- subset(sc, Season == "2022-2023" & Crop_type == "Plant Cane")
  b <- bg_analysis(pl, "Yield", "max_LAI", screening = FALSE, models = c("constant", "linear"),
                   min_points = 6, cv = list(k = 3, repeats = 1), boot = list(B = 0), verbose = FALSE)
  expect_s3_class(b, "bg_analysis")
})

test_that("cluster resampling keeps clusters whole and folds do not split clusters", {
  cl <- rep(c("a", "b", "c", "d", "e"), times = c(3, 2, 4, 1, 5))
  cnt <- boundarygap:::.boot_counts(length(cl), cl, 20, seed = 1)
  for (w in cnt) for (g in unique(cl)) expect_equal(length(unique(w[cl == g])), 1L)
  expect_true(all(vapply(cnt, function(w) any(w == 0L) || all(w >= 1L), logical(1))))
  set.seed(1); f <- boundarygap:::.make_folds(length(cl), 3, cl)
  for (g in unique(cl)) expect_equal(length(unique(f[cl == g])), 1L)
  rows <- boundarygap:::.boot_counts(10, NULL, 5, seed = 2)
  expect_true(all(vapply(rows, sum, numeric(1)) == 10))
})

test_that("analysis with a cluster column runs and records the setting", {
  d <- bg_simulate(300, seed = 41)
  d2 <- rbind(d, transform(d, year = d$year + 1L))     # every farm observed twice
  a <- bg_analysis(d2, "yield", c("nitrogen", "irrigations"), screening = FALSE, cluster = "farm_id",
                   models = c("constant", "increasing_constant"), cv = list(k = 3, repeats = 1),
                   boot = list(B = 12), verbose = FALSE)
  expect_equal(a$settings$cluster, "farm_id")
  expect_equal(a$factors$nitrogen$boot$B, 12L)
  expect_error(bg_analysis(d2, "yield", "nitrogen", cluster = "nope", screening = FALSE, verbose = FALSE))
  expect_s3_class(bg_gap(a), "bg_gap")
  nf <- sum(vapply(a$factors, function(f) f$best$model != "constant", logical(1)))
  if (nf >= 2L) expect_s3_class(bg_pairwise_ceiling_test(a), "bg_pairtest") else expect_error(bg_pairwise_ceiling_test(a))
})
