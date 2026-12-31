#' Simulate a farm survey with a known boundary
#'
#' Yield is the minimum of several known piecewise-linear response functions
#' (Liebig's law) multiplied by an efficiency factor drawn from a Beta
#' distribution (losses due to unmeasured causes). Because the truth is known,
#' this generator is useful for tests, teaching and method comparison.
#'
#' @param n Number of farm-year records.
#' @param n_zones Number of agro-ecological zones.
#' @param years Vector of years.
#' @param noise Standard deviation of additive measurement error (t/ha).
#' @param loss_shape Beta shape parameters (`c(a, b)`) for unmeasured losses.
#' @param seed Random seed.
#' @return A data frame with attribute `"truth"` (list with the true curves and
#'   `ymax`).
#' @export
#' @examples
#' d <- bg_simulate(300, seed = 1)
#' head(d)
bg_simulate <- function(n = 500L, n_zones = 3L, years = 2019:2021, noise = 0.15,
                        loss_shape = c(1, 5), seed = 1L) {
  set.seed(seed)
  ymax <- 10
  f_n <- function(x) 4 + (ymax - 4) * pmin(x, 140) / 140
  f_irr <- function(x) 5 + (ymax - 5) * pmin(x, 6) / 6
  f_sow <- function(x) ifelse(x < 15, 6 + (ymax - 6) * x / 15, ifelse(x <= 30, ymax, ymax - 0.12 * (x - 30)))
  f_dens <- function(x) ifelse(x < 300, 5 + (ymax - 5) * (x - 150) / 150, ymax - 0.012 * (x - 300))
  f_om <- function(x) 7 + 1.0 * x
  zone <- sample(paste0("Z", seq_len(n_zones)), n, replace = TRUE)
  zs <- match(zone, paste0("Z", seq_len(n_zones)))
  d <- data.frame(
    farm_id = sprintf("F%04d", seq_len(n)),
    year = sample(years, n, replace = TRUE),
    zone = zone,
    nitrogen = pmin(pmax(rnorm(n, 150 + 15 * (zs - 2), 60), 0), 260),
    irrigations = pmin(pmax(round(rnorm(n, 6.5, 2.8)), 0), 10),
    sowing_delay = pmin(pmax(rnorm(n, 22, 13), 0), 70),
    plant_density = pmin(pmax(rnorm(n, 290, 70), 150), 450),
    soil_om = runif(n, 0.5, 3),
    noise_var = rnorm(n)
  )
  F <- cbind(nitrogen = f_n(d$nitrogen), irrigations = f_irr(d$irrigations),
             sowing_delay = f_sow(d$sowing_delay), plant_density = f_dens(d$plant_density),
             soil_om = f_om(d$soil_om))
  pot <- apply(F, 1, min)
  d$yield <- pmax(pot * (1 - rbeta(n, loss_shape[1], loss_shape[2])) + rnorm(n, 0, noise), 0.2)
  attr(d, "truth") <- list(ymax = ymax,
                           f = list(nitrogen = f_n, irrigations = f_irr, sowing_delay = f_sow,
                                    plant_density = f_dens, soil_om = f_om),
                           potential = pot)
  d
}
