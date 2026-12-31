## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.width = 7, fig.height = 4.6, dpi = 90)
library(boundarygap)

## ----data---------------------------------------------------------------------
d <- bg_simulate(500, seed = 1)
head(d)
bg_validate(d, "yield", c("nitrogen", "irrigations", "sowing_delay"), id = "farm_id", year = "year")

## ----analysis, results = "hide"-----------------------------------------------
a <- bg_analysis(
  d, "yield", c("nitrogen", "irrigations", "sowing_delay"),
  methods = c("quantile_95", "max"),
  models = c("constant", "linear", "increasing_constant", "three_segment"),
  screening = FALSE,
  cv = list(k = 3, repeats = 1),   # small settings to keep the vignette fast
  boot = list(B = 30),
  verbose = FALSE
)

## ----summary------------------------------------------------------------------
summary(a)

## ----factor-------------------------------------------------------------------
plot_factor(a, "nitrogen")

## ----models-------------------------------------------------------------------
plot_models(a, "sowing_delay")
plot_cv(a)

## ----ranges-------------------------------------------------------------------
r <- bg_optimal_ranges(a)
r$table[, c("factor", "type", "opt_lower", "opt_upper", "pct_below", "pct_within", "pct_above")]
plot_ranges(r)
plot_lost_area(a)

## ----gap----------------------------------------------------------------------
g <- bg_gap(a, by = "zone")
g$summary[, c("group", "Yp", "actual_pct", "unexplained_pct", "explained_pct")]
plot_gap(g)
plot_attribution(g)
bg_ceiling(a)

## ----sens---------------------------------------------------------------------
bg_gap_sensitivity(a)

## ----scenario-----------------------------------------------------------------
sc <- bg_scenario(a)
sc$summary[, c("factor", "pct_farms_benefit", "mean_expected_gain")]
plot_scenario(sc)

## ----real-data----------------------------------------------------------------
data(sugarcane)
table(sugarcane$Season, sugarcane$Crop_type)
plant <- subset(sugarcane, Season == "2022-2023" & Crop_type == "Plant Cane")
vars <- c("crop_cycle_days", "max_LAI", "irrigation_interval",
          "sesamia_bored_internodes_percent", "cogongrass_infested_m2", "leaf_N_at_grand_growth")

## ----real-analysis, results = "hide"------------------------------------------
ra <- bg_analysis(
  plant, "Yield", vars,
  methods = "quantile_95",
  models = c("constant", "linear", "increasing_constant", "constant_decreasing"),
  screening = FALSE,
  min_points = 6,
  cv = list(k = 3, repeats = 1),   # small settings to keep the vignette fast
  boot = list(B = 20),
  verbose = FALSE
)

## ----real-results-------------------------------------------------------------
summary(ra)
plot_factor(ra, "sesamia_bored_internodes_percent")
bg_gap(ra)$summary[, c("Yp", "actual_pct", "unexplained_pct", "explained_pct")]

## ----sim-data-----------------------------------------------------------------
data(sugarcane_sim)
sim <- sugarcane_sim
str(sim)

## ----sim-analysis, results = "hide"-------------------------------------------
sa <- bg_analysis(
  sim, "Sugarcane_Yield_t_ha",
  c("Soil_Available_P_mg_kg", "Soil_Available_K_mg_kg", "Soil_Available_N_mg_kg"),
  methods = "quantile_95",
  models = c("constant", "linear", "increasing_constant", "increasing_decreasing"),
  screening = FALSE,
  cv = list(k = 3, repeats = 1),
  boot = list(B = 20),
  verbose = FALSE
)

## ----sim-results--------------------------------------------------------------
summary(sa)
plot_factor(sa, "Soil_Available_K_mg_kg")

## ----seasons, eval = FALSE----------------------------------------------------
# d2 <- bg_stack_years(`2021` = survey_2021, `2022` = survey_2022)
# s <- bg_by_year(d2, "year", strata = "crop_type", response = "yield",
#                 predictors = c("nitrogen", "irrigations"))
# tr <- bg_gap_trend(s)
# plot_gap_trend(tr)
# bg_compare_potential(s, reference = c(170, 180))   # external reference potential

## ----cluster, eval = FALSE----------------------------------------------------
# a <- bg_analysis(pooled, "yield", c("nitrogen", "irrigations"), cluster = "field_id")

## ----report, eval = FALSE-----------------------------------------------------
# bg_report(a, "report.html")                  # English
# bg_report(a, "report_fa.html", lang = "fa")  # Persian, right-to-left

