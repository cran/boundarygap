# boundarygap 0.1.0
* First release: full BLA pipeline, 8 boundary shapes, 6 boundary-point strategies,
  pipeline cross-validation, bootstrap, yield-gap decomposition, ggplot2 graphics.

# boundarygap 0.1.0 (additions)
* `bg_optimal_ranges()`, `bg_lost_area()` with `plot_ranges()`, `plot_lost_area()`.
* `bg_fit_frontier()` and boundary methods `"frontier"` / `"frontier_exp"` (composed-error maximum likelihood).
* `bg_report()`: self-contained HTML report in English or Persian.
* `bg_pairwise_ceiling_test()` / `plot_pairwise()`: bootstrap test of equal attainable yield between variables.
* `bg_scenario()` / `plot_scenario()`: farm-level gains from correcting each variable; the report now has 14 sections.
* `bg_interactions()`, `plot_interactions()`, `plot_interaction()`: collinearity, co-limitation and boundary-shift diagnostics; report now has 15 sections.
* `bg_stack_years()`, `bg_by_year()`, `bg_gap_trend()`, `plot_gap_trend()`: multi-season analysis; `bg_compare_potential()`, `plot_potential_ladder()`: comparison with an external reference potential. Gap functions now handle strata where every boundary is constant.
* `tidy()` / `glance()` methods (via the `generics` package), `bg_map_gap()` (field-level gap map), English and Persian vignettes; all code comments and internal helpers are documented in English.
* Example data: `sugarcane` (two-season field survey subset, 732 fields) and `sugarcane_sim` (simulated soil nutrients and yield, 1500 fields), with documentation, installed CSVs and worked vignette examples.
* `cluster` argument of `bg_analysis()`: bootstrap over clusters (e.g. fields observed in several seasons) and cross-validation folds that keep clusters whole; bootstrap replicates are now paired across variables.
* Authors and contributors updated.
