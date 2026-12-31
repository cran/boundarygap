# boundarygap

Boundary line analysis (BLA) for yield-gap studies, from raw survey data to
publication-ready figures. Independent of any comparative-performance method.

```r
library(boundarygap)
d <- bg_simulate(800)                                   # or your survey data
bg_validate(d, "yield", c("nitrogen", "irrigations"))   # 1 check
p <- bg_preprocess(d, "yield", c("nitrogen", "irrigations"), id = "farm_id", year = "year")

a <- bg_analysis(p$data, "yield",
                 c("nitrogen", "irrigations", "sowing_delay", "plant_density"),
                 methods = c("quantile_95", "max", "quantreg_95"))   # first = primary
summary(a)                          # chosen function, knots, plateau, 95% bootstrap CIs
plot_factor(a, "nitrogen")          # main figure
plot_models(a, "sowing_delay")      # all 8 candidate shapes
plot_cv(a)                          # model-selection heatmap

g <- bg_gap(a, by = "zone")         # potential = min of boundaries (Liebig)
g; plot_gap(g); plot_attribution(g)
```

Gap logic: boundaries are rescaled to a common ceiling (`bg_ceiling()`), potential = ceiling x min of relative responses,
actual + unexplained + explained = 100% of the ceiling; attribution by Shapley values (additive);
`bg_table2()` reproduces the per-variable layout of Hajjarpoor et al. (2018). Use `bg_analysis_by()` to fit within strata.

Pipeline: validate -> preprocess (duplicates, units, moisture) -> screen
(correlation + boundary-aware pseudo-R1) -> flag outliers (by tail) -> bin ->
select boundary points (`max`, `quantile_<p>`, `upper_envelope`, `local_maxima`,
`quantreg_<p>`, `envelope_lp`) -> fit 8 constrained piecewise-linear shapes ->
pipeline-level cross-validation + one-SE rule -> bootstrap -> sensitivity to
outliers -> yield gap (explained / unexplained) and attribution.

Shapes: `constant`, `linear`, `increasing_constant`, `constant_decreasing`,
`increasing_decreasing`, `constant_increasing`, `decreasing_constant`,
`three_segment` (increasing-constant-decreasing).

Reference: Kamkar et al. (2025) *Agricultural Systems* 228, 104392.

Default ceiling is the mean of the variable-specific plateaus (as in Hajjarpoor et al. 2018); `ceiling = "joint"` and `bg_gap_sensitivity()` give the sensitivity analysis.

Example data: `data(sugarcane)` (732 fields from two seasons: six explanatory variables, season, crop type and yield) and `data(sugarcane_sim)` (simulated soil nutrients and yield, 1500 fields; not field observations). Raw CSVs are in `system.file("extdata", package = "boundarygap")`.
