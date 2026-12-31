# =============================================================================
# run_all_boundarygap.R
# Runs every function of the 'boundarygap' package on the bundled data and saves
# all outputs (tables, figures, reports, R objects) into one folder.
#
# How to use
#   1. install.packages("boundarygap_0.1.0.tar.gz", repos = NULL, type = "source")
#   2. Edit the SETTINGS block below (output folder, speed/quality).
#   3. source("run_all_boundarygap.R")      # or run it section by section
#
# Output folder layout
#   tables/   CSV tables        figures/  PNG figures
#   reports/  HTML reports      objects/  RDS objects      logs/  run log, manifest
# =============================================================================

# ----------------------------- SETTINGS --------------------------------------
quick   <- FALSE                  # TRUE: small settings for a fast test run
out_dir <- "boundarygap_outputs"  # output folder (created if missing)
dpi     <- 200                    # figure resolution
cores   <- 2                      # cores for the bootstrap (ignored on Windows)
seed    <- 123

B       <- if (quick) 30 else 200      # bootstrap replicates
cv_k    <- if (quick) 3 else 5         # cross-validation folds
cv_rep  <- if (quick) 1 else 2         # cross-validation repeats
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({ library(boundarygap); library(ggplot2) })
set.seed(seed)

dir_tab <- file.path(out_dir, "tables");  dir_fig <- file.path(out_dir, "figures")
dir_rep <- file.path(out_dir, "reports"); dir_obj <- file.path(out_dir, "objects")
dir_log <- file.path(out_dir, "logs")
for (d in c(dir_tab, dir_fig, dir_rep, dir_obj, dir_log)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ----------------------------- helpers ---------------------------------------
log_lines <- character()
tab <- function(x, name) {                      # save a table as CSV
  utils::write.csv(as.data.frame(x), file.path(dir_tab, paste0(name, ".csv")), row.names = FALSE, fileEncoding = "UTF-8")
  invisible(x)
}
fig <- function(p, name, w = 8, h = 5) {        # save a figure with bg_save()
  bg_save(p, file.path(dir_fig, paste0(name, ".png")), width = w, height = h, dpi = dpi)
  invisible(p)
}
txt <- function(x, name) {                      # save printed output as text
  writeLines(utils::capture.output(print(x)), file.path(dir_tab, paste0(name, ".txt")))
  invisible(x)
}
step <- function(label, expr) {                 # run one step; log success or the error
  t0 <- Sys.time()
  res <- tryCatch({ eval.parent(substitute(expr)); "ok" }, error = function(e) paste0("ERROR: ", conditionMessage(e)))
  line <- sprintf("%-58s %-8s %6.1fs", label, if (res == "ok") "ok" else "FAILED", as.numeric(Sys.time() - t0, units = "secs"))
  if (res != "ok") line <- paste0(line, "   <- ", res)
  message(line); log_lines <<- c(log_lines, line)
  invisible(res == "ok")
}

# ============================ 0. PACKAGE BASICS ===============================
step("0. bg_models(), bg_palette(), bg_theme()", {
  tab(data.frame(model = bg_models()), "00_models")
  tab(data.frame(name = names(bg_palette()), colour = unname(bg_palette())), "00_palette")
  demo <- ggplot(data.frame(x = seq_along(bg_palette()), y = 1, name = names(bg_palette())), aes(x, y, fill = name)) +
    geom_tile(colour = "white") + scale_fill_manual(values = bg_palette()) + labs(title = "bg_palette()", x = NULL, y = NULL) +
    bg_theme() + theme(axis.text = element_blank(), legend.position = "right")
  fig(demo, "00_palette_theme", 8, 3)
})

# ============================ 1. DATA =========================================
real  <- boundarygap::sugarcane                 # real two-season field survey
simsc <- boundarygap::sugarcane_sim             # simulated soil nutrients + yield
resp  <- "Yield"
vars  <- c("crop_cycle_days", "max_LAI", "irrigation_interval",
           "sesamia_bored_internodes_percent", "cogongrass_infested_m2", "leaf_N_at_grand_growth")
focus <- subset(real, Season == "2022-2023" & Crop_type == "Plant Cane")   # one stratum for single-stratum examples
tab(utils::head(real, 20), "01_data_sugarcane_head")
tab(as.data.frame(table(real$Season, real$Crop_type)), "01_data_counts_season_crop")

# ============================ 2. DESIGN & VALIDATION ==========================
step("2a. bg_sample_size(), bg_check_design()", {
  tab(data.frame(N = c(500, 2000, 5000, Inf), n = vapply(c(500, 2000, 5000, Inf), bg_sample_size, integer(1))), "02_sample_size")
  tab(bg_check_design(real, vars, zone = "Crop_type"), "02_check_design")
})
step("2b. bg_validate()", {
  v <- bg_validate(real, resp, vars, zone = "Crop_type"); tab(v, "02_validation"); txt(v, "02_validation")
})
step("2c. bg_preprocess() on a simulated survey", {
  s0 <- bg_simulate(300, seed = 1); s0$moisture <- runif(300, 10, 18); s0 <- rbind(s0, s0[5, ])   # one duplicate
  p <- bg_preprocess(s0, "yield", "nitrogen", id = "farm_id", year = "year", yield_unit_from = "t/ha",
                     yield_unit_to = "kg/ha", moisture = "moisture", moisture_target = 14, transform = list(nitrogen = sqrt))
  tab(p$log, "02_preprocess_log"); tab(utils::head(p$data, 20), "02_preprocess_head")
})

# ============================ 3. SCREENING & OUTLIERS =========================
step("3a. bg_screen() + plot_screen()", {
  sc <- bg_screen(focus, resp, vars); tab(sc, "03_screen"); txt(sc, "03_screen"); fig(plot_screen(sc), "03_screen", 7, 4)
  for (m in c("spearman", "dcor")) tab(bg_screen(focus, resp, vars, correlation = m), paste0("03_screen_", m))
})
step("3b. bg_outliers()", {
  o <- bg_outliers(focus, resp, "max_LAI", methods = c("standardized_residual", "robust_residual", "mad", "iqr", "mahalanobis"))
  tab(cbind(row = seq_len(nrow(o)), o)[o$outlier, ], "03_outliers_flagged"); tab(as.data.frame(colSums(o[sapply(o, is.logical)])), "03_outliers_counts")
})

# ============================ 4. BINNING & BOUNDARY POINTS ====================
step("4a. bg_bin()", {
  for (m in c("quantile", "equal_width", "natural")) {
    b <- bg_bin(focus$max_LAI, 8, method = m); tab(b$table, paste0("04_bins_", m))
  }
})
step("4b. bg_boundary_points() - all methods", {
  methods <- c("max", "quantile_95", "quantile_99", "upper_envelope", "local_maxima", "quantreg_95", "envelope_lp", "frontier", "frontier_exp")
  pts <- lapply(methods, function(m) { p <- bg_boundary_points(focus, resp, "sesamia_bored_internodes_percent", m, min_points = 6); cbind(method = m, p$points) })
  allp <- do.call(rbind, pts); tab(allp, "04_boundary_points_all_methods")
  sel <- allp[!allp$method %in% c("quantreg_95", "envelope_lp", "frontier", "frontier_exp"), ]
  g <- ggplot() + geom_point(data = focus, aes(sesamia_bored_internodes_percent, Yield), colour = bg_palette("raw"), alpha = .5) +
    geom_point(data = sel, aes(x, y), colour = bg_palette("boundary"), size = 2.4) + facet_wrap(~method) +
    labs(x = "sesamia bored internodes percent", y = "Yield", title = "Boundary points by selection method") + bg_theme()
  fig(g, "04_boundary_points_methods", 9, 6)
})

# ============================ 5. SINGLE BOUNDARY FITS =========================
step("5. bg_fit_model(), bg_fit_frontier(), predict(), bg_optimum(), tidy(), glance()", {
  x <- focus$sesamia_bored_internodes_percent; y <- focus$Yield
  fits <- lapply(bg_models(), function(m) bg_fit_model(x, y, model = m, loss = "quantile", tau = 0.95))
  names(fits) <- bg_models()
  have_generics <- requireNamespace("generics", quietly = TRUE)
  tab(do.call(rbind, lapply(fits, function(f) if (have_generics) generics::tidy(f) else data.frame(model = f$model))), "05_fit_parameters")
  if (have_generics) tab(do.call(rbind, lapply(fits, generics::glance)), "05_fit_glance")
  xs <- seq(min(x), max(x), length.out = 200)
  cur <- do.call(rbind, lapply(names(fits), function(m) data.frame(model = m, x = xs, y = predict(fits[[m]], xs))))
  tab(cur, "05_fit_curves")
  g <- ggplot() + geom_point(aes(x, y), data = data.frame(x = x, y = y), colour = bg_palette("raw"), alpha = .5) +
    geom_line(aes(x, y), data = cur, colour = bg_palette("curve"), linewidth = 1) + facet_wrap(~model, nrow = 2) +
    labs(x = "sesamia bored internodes percent", y = "Yield", title = "All eight boundary shapes (quantile fit, tau = 0.95)") + bg_theme()
  fig(g, "05_fit_all_shapes", 10, 5.5)
  fr <- lapply(c("increasing_constant", "constant_decreasing", "linear", "constant"), function(m) bg_fit_frontier(x, y, m))
  tab(data.frame(model = vapply(fr, function(f) f$model, ""), aic = vapply(fr, function(f) f$aic, 0),
                 sigma_v = vapply(fr, function(f) f$sigma_v, 0), sigma_u = vapply(fr, function(f) f$sigma_u, 0),
                 degenerate = vapply(fr, function(f) isTRUE(f$degenerate), TRUE)), "05_frontier_fits")
  tab(do.call(rbind, lapply(fits, function(f) as.data.frame(bg_optimum(f)))), "05_optimum")
})

# ============================ 6. MAIN ANALYSIS (one stratum) ==================
a <- NULL
step("6a. bg_analysis()", {
  a <<- bg_analysis(focus, resp, vars, methods = c("quantile_95", "max", "quantreg_95"), models = bg_models(),
                    screening = FALSE, min_points = 6, cv = list(k = cv_k, repeats = cv_rep),
                    boot = list(B = B, cores = cores), seed = seed, verbose = FALSE)
  saveRDS(a, file.path(dir_obj, "analysis_focus.rds"))
})
if (!is.null(a)) {
  step("6b. summary(), bg_coef(), bg_compare(), tidy(), glance()", {
    txt(summary(a), "06_summary"); tab(bg_coef(a), "06_coef"); tab(bg_compare(a), "06_compare_methods_models")
    if (requireNamespace("generics", quietly = TRUE)) { tab(generics::tidy(a), "06_tidy"); tab(generics::glance(a), "06_glance") }
  })
  step("6c. plot_factor(), plot_models(), plot_boot() for every variable", {
    for (v in names(a$factors)) {
      fig(plot_factor(a, v), paste0("06_factor_", v), 8, 5.2)
      fig(plot_models(a, v), paste0("06_models_", v), 10, 5.6)
      if (!is.null(a$factors[[v]]$boot)) fig(plot_boot(a, v), paste0("06_boot_", v), 9, 3.4)
      fig(plot_outliers(a, v), paste0("06_outliers_", v), 7.5, 5)
    }
  })
  step("6d. plot_cv(), plot_screen(), plot() generic", {
    fig(plot_cv(a), "06_cv_heatmap", 8, 4.2)
    fig(plot(a, "cv"), "06_plot_generic_cv", 8, 4.2)
    fig(plot(a, "factor", predictor = names(a$factors)[1]), "06_plot_generic_factor", 8, 5.2)
  })
}

# ============================ 7. POTENTIAL & YIELD GAP ========================
if (!is.null(a)) {
  step("7a. bg_ceiling() - every ceiling type", {
    for (t in c("mean", "joint", "median", "observed", "quantile")) { cl <- bg_ceiling(a, t); tab(cl$table, paste0("07_ceiling_", t)); txt(cl, paste0("07_ceiling_", t)) }
  })
  g <- NULL
  step("7b. bg_potential(), bg_gap(), as.data.frame(), tidy(), glance()", {
    tab(bg_potential(a), "07_potential_records")
    g <<- bg_gap(a); saveRDS(g, file.path(dir_obj, "gap_focus.rds"))
    txt(g, "07_gap_print"); tab(g$summary, "07_gap_summary"); tab(g$attribution, "07_gap_attribution")
    tab(as.data.frame(g), "07_gap_records"); if (!is.null(g$uncertainty)) tab(g$uncertainty, "07_gap_uncertainty")
  })
  step("7c. bg_gap_sensitivity(), bg_table2()", { tab(bg_gap_sensitivity(a), "07_gap_sensitivity"); tab(bg_table2(a), "07_table2") })
  if (!is.null(g)) step("7d. plot_gap(), plot_attribution() x3, plot_ceiling(), plot()", {
    fig(plot_gap(g), "07_gap", 9, 4.8)
    for (t in c("explained", "limiting", "standalone")) fig(plot_attribution(g, t), paste0("07_attribution_", t), 8, 4.2)
    fig(plot_ceiling(g), "07_ceiling", 9, 4.5); fig(plot(g, "gap"), "07_plot_generic_gap", 9, 4.8)
  })
}

# ============================ 8. RANGES, LOST AREA, PAIRS, SCENARIOS ==========
if (!is.null(a)) {
  step("8a. bg_optimal_ranges() + plot_ranges()", { r <- bg_optimal_ranges(a); tab(r$table, "08_optimal_ranges"); fig(plot_ranges(r), "08_optimal_ranges", 11, 6) })
  step("8b. bg_lost_area() + plot_lost_area()", {
    l <- bg_lost_area(a); tab(l$table, "08_lost_area"); fig(plot_lost_area(l), "08_lost_area_curves", 11, 6); fig(plot_lost_area(l, "rank"), "08_lost_area_rank", 9, 4.5)
  })
  step("8c. bg_pairwise_ceiling_test() + plot_pairwise()", { p <- bg_pairwise_ceiling_test(a); tab(p, "08_pairwise_ceiling"); fig(plot_pairwise(p), "08_pairwise_ceiling", 9, 4.8) })
  step("8d. bg_scenario() + plot_scenario() x3", {
    sc <- bg_scenario(a); tab(sc$summary, "08_scenario_summary"); tab(sc$farms, "08_scenario_farms")
    for (w in c("mean", "priority", "distribution")) fig(plot_scenario(sc, w), paste0("08_scenario_", w), 9.5, 4.6)
    v <- names(a$factors)[2]; sc2 <- bg_scenario(a, values = stats::setNames(list(stats::median(focus[[v]])), v)); tab(sc2$summary, "08_scenario_target_value")
  })
  step("8e. bg_interactions() + plot_interactions() x3 + plot_interaction()", {
    ia <- bg_interactions(a, B = if (quick) 30 else 100, cores = cores); tab(ia$shift, "08_interactions_shift"); tab(ia$colimit, "08_interactions_colimit")
    tab(as.data.frame(ia$cor), "08_interactions_cor")
    for (w in c("shift", "cor", "colimit")) fig(plot_interactions(ia, w), paste0("08_interactions_", w), 8.5, 4.8)
    nf <- names(a$factors)[vapply(a$factors, function(f) f$best$model != "constant", TRUE)]
    if (length(nf) >= 2) fig(plot_interaction(a, nf[1], nf[2]), "08_interaction_pair", 8, 5.2)
  })
}

# ============================ 9. SEASONS AND STRATA ===========================
step("9a. bg_stack_years(), bg_by_year(), bg_analysis_by()", {
  s21 <- subset(real, Season == "2021-2022", select = -Season); s22 <- subset(real, Season == "2022-2023", select = -Season)
  stacked <- bg_stack_years(`2021-2022` = s21, `2022-2023` = s22); tab(as.data.frame(table(stacked$year, stacked$Crop_type)), "09_stacked_counts")
  mod <- if (quick) c("constant", "linear", "increasing_constant", "constant_decreasing") else bg_models()
  sy <<- bg_by_year(stacked, "year", strata = "Crop_type", response = resp, predictors = vars, methods = "quantile_95", models = mod,
                    screening = FALSE, min_points = 6, cv = list(k = cv_k, repeats = cv_rep), boot = list(B = B, cores = cores),
                    seed = seed, verbose = FALSE)
  saveRDS(sy, file.path(dir_obj, "analysis_by_year_crop.rds")); txt(sy, "09_by_year_summary")
  tab(sy$info, "09_strata_info"); tab(bg_table2(sy), "09_table2_by_stratum")
  by_crop <- bg_analysis_by(real, "Crop_type", response = resp, predictors = vars[2:4], methods = "quantile_95", models = mod[1:3],
                            screening = FALSE, min_points = 6, cv = list(k = 3, repeats = 1), boot = list(B = 0), verbose = FALSE)
  tab(do.call(rbind, lapply(names(by_crop$analyses), function(g) cbind(stratum = g, bg_coef(by_crop$analyses[[g]])))), "09_analysis_by_crop_coef")
})
if (exists("sy")) {
  step("9b. bg_gap() on strata, bg_gap_trend(), plot_gap_trend() x3", {
    gs <- bg_gap(sy); tab(gs$summary, "09_gap_summary"); tab(gs$attribution, "09_gap_attribution")
    fig(plot_gap(gs), "09_gap_strata", 10, 5); fig(plot_attribution(gs), "09_attribution_strata", 10, 5); fig(plot_ceiling(gs), "09_ceiling_strata", 10, 5)
    tr <- bg_gap_trend(sy); txt(tr, "09_trend"); tab(tr$summary, "09_trend_summary"); tab(tr$changes, "09_trend_changes"); tab(tr$coef, "09_trend_boundary_coef")
    for (w in c("composition", "ceiling", "attribution")) fig(plot_gap_trend(tr, w), paste0("09_trend_", w), 9.5, 4.8)
  })
  step("9c. bg_compare_potential() + plot_potential_ladder()", {
    pc <- bg_compare_potential(sy, reference = c(170, 180)); tab(as.data.frame(unclass(pc)), "09_potential_vs_reference")
    fig(plot_potential_ladder(pc), "09_potential_ladder", 10, 4.8)
  })
  step("9d. strata: ranges, lost area, scenarios", {
    r <- bg_optimal_ranges(sy); tab(r$table, "09_optimal_ranges_strata"); fig(plot_ranges(r), "09_optimal_ranges_strata", 12, 8)
    l <- bg_lost_area(sy); tab(l$table, "09_lost_area_strata"); fig(plot_lost_area(l), "09_lost_area_strata", 12, 8)
    sc <- bg_scenario(sy); tab(sc$summary, "09_scenario_strata"); fig(plot_scenario(sc), "09_scenario_strata", 10, 5.5)
  })
  step("9e. bg_report() - English and Persian", {
    bg_report(sy, file.path(dir_rep, "report_seasons_en.html"), lang = "en", reference = c(170, 180), title = "Sugarcane survey: boundary line analysis by season")
    bg_report(sy, file.path(dir_rep, "report_seasons_fa.html"), lang = "fa", reference = c(170, 180))
    if (!is.null(a)) bg_report(a, file.path(dir_rep, "report_single_stratum_en.html"), lang = "en")
  })
}

# ============================ 10. SIMULATED DATA ==============================
step("10a. bg_simulate() with known truth + analysis + gap map + frontier + cluster", {
  sim <- bg_simulate(600, seed = 1); sim$lon <- stats::runif(600, 48, 49); sim$lat <- stats::runif(600, 31, 32)
  sp <- c("nitrogen", "irrigations", "sowing_delay", "plant_density", "soil_om")
  sa <- bg_analysis(sim, "yield", sp, methods = c("quantile_95", "frontier"), models = c("constant", "linear", "increasing_constant", "three_segment"),
                    screening = FALSE, cv = list(k = 3, repeats = 1), boot = list(B = if (quick) 20 else 60, cores = cores), seed = seed, verbose = FALSE)
  saveRDS(sa, file.path(dir_obj, "analysis_simulated.rds"))
  cf <- bg_coef(sa); cf$true_ymax <- attr(sim, "truth")$ymax; tab(cf, "10_simulated_estimates_vs_truth")
  fig(plot_factor(sa, "nitrogen"), "10_simulated_factor_nitrogen", 8, 5.2); fig(plot_factor(sa, "sowing_delay"), "10_simulated_factor_sowing", 8, 5.2)
  gs <- bg_gap(sa); tab(gs$summary, "10_simulated_gap")
  for (w in c("unexplained", "explained", "total", "limiting")) fig(bg_map_gap(sa, "lon", "lat", which = w), paste0("10_map_gap_", w), 7, 5.5)
  sim2 <- rbind(sim, sim)   # every farm observed twice -> cluster bootstrap
  ac <- bg_analysis(sim2, "yield", c("nitrogen", "irrigations"), models = c("constant", "increasing_constant"), screening = FALSE,
                    cluster = "farm_id", cv = list(k = 3, repeats = 1), boot = list(B = if (quick) 20 else 60, cores = cores), verbose = FALSE)
  tab(bg_coef(ac), "10_cluster_bootstrap_coef")
})
step("10b. bg_analysis() on the simulated soil data (sugarcane_sim)", {
  sp2 <- grep("^Soil", names(simsc), value = TRUE)
  s2 <- bg_analysis(simsc, "Sugarcane_Yield_t_ha", sp2, methods = "quantile_95", models = c("constant", "linear", "increasing_constant", "increasing_decreasing"),
                    screening = FALSE, cv = list(k = 3, repeats = 1), boot = list(B = if (quick) 20 else 60, cores = cores), seed = seed, verbose = FALSE)
  tab(bg_coef(s2), "10_sugarcane_sim_coef"); for (v in sp2) fig(plot_factor(s2, v), paste0("10_sugarcane_sim_", v), 8, 5.2)
  g2 <- bg_gap(s2, by = "Year"); tab(g2$summary, "10_sugarcane_sim_gap_by_year") ; fig(plot_gap(g2), "10_sugarcane_sim_gap", 10, 5)
})

# ============================ 11. WRAP-UP =====================================
writeLines(log_lines, file.path(dir_log, "run_log.txt"))
writeLines(utils::capture.output(utils::sessionInfo()), file.path(dir_log, "session_info.txt"))
files <- list.files(out_dir, recursive = TRUE)
manifest <- data.frame(file = files, kb = round(file.size(file.path(out_dir, files)) / 1024, 1))
utils::write.csv(manifest, file.path(dir_log, "00_manifest.csv"), row.names = FALSE)
message(sprintf("\nDone: %d files in '%s' (%d steps failed).", nrow(manifest), out_dir, sum(grepl("FAILED", log_lines))))
