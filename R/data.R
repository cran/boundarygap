#' Sugarcane field survey: management, crop and pest variables with yield
#'
#' A subset of two seasons (2021-2022 and 2022-2023) of a sugarcane field
#' survey: six quantitative explanatory variables, the season and the crop type
#' (plant cane or ratoon), and the cane yield of each field. Field identifiers
#' and other columns were removed. Plant cane and ratoon fields have different
#' attainable yields and should be analysed separately, and the two seasons
#' differ strongly in weather; see [bg_by_year()].
#'
#' The raw file is also installed as a CSV:
#' `system.file("extdata", "sugarcane.csv", package = "boundarygap")`.
#'
#' @format A data frame with 732 rows and 9 variables:
#' \describe{
#'   \item{Season}{Survey season: `"2021-2022"` or `"2022-2023"`.}
#'   \item{Crop_type}{`"Plant Cane"` or `"Ratoon Cane"`.}
#'   \item{crop_cycle_days}{Length of the crop cycle (days).}
#'   \item{max_LAI}{Maximum leaf area index.}
#'   \item{irrigation_interval}{Irrigation interval (days).}
#'   \item{sesamia_bored_internodes_percent}{Internodes bored by *Sesamia* (percent).}
#'   \item{cogongrass_infested_m2}{Area infested by cogongrass (square metres).}
#'   \item{leaf_N_at_grand_growth}{Leaf nitrogen at the grand growth stage (percent).}
#'   \item{Yield}{Sugarcane yield (t/ha).}
#' }
#' @source Field survey conducted by Abolfazl Derakhshan, agronomy researcher at the
#'   Sugarcane & By-products Development Research & Training Institute of
#'   Khuzestan (Iran), in the 2021-2022 and 2022-2023 seasons. The data have not been
#'   published elsewhere and are released with the package for open use under the
#'   package license; please cite the package ([citation()]).
#' @seealso [sugarcane_sim] for a simulated data set with soil nutrients.
#' @examples
#' data(sugarcane)
#' table(sugarcane$Season, sugarcane$Crop_type)
#' plant <- subset(sugarcane, Season == "2022-2023" & Crop_type == "Plant Cane")
#' bg_validate(plant, "Yield", c("max_LAI", "crop_cycle_days"))
"sugarcane"

#' Simulated sugarcane data: soil nutrients and cane yield, 2021-2023
#'
#' A **simulated** (not observed) data set with one row per field and season: five
#' soil nutrient concentrations (available phosphorus, potassium, iron, manganese
#' and nitrogen) and sugarcane yield. It is intended only for learning and testing
#' boundary line analysis with continuous soil variables. Because the values are
#' simulated, results obtained from them illustrate the method and carry no
#' agronomic meaning.
#'
#' The raw file is also installed as a CSV:
#' `system.file("extdata", "sugarcane_sim.csv", package = "boundarygap")`.
#'
#' @format A data frame with 1500 rows (500 per season) and 7 variables:
#' \describe{
#'   \item{Year}{Season (integer: 2021, 2022 or 2023).}
#'   \item{Soil_Available_P_mg_kg}{Available soil phosphorus (mg/kg).}
#'   \item{Soil_Available_K_mg_kg}{Available soil potassium (mg/kg).}
#'   \item{Soil_Available_Fe_mg_kg}{Available soil iron (mg/kg).}
#'   \item{Soil_Available_Mn_mg_kg}{Available soil manganese (mg/kg).}
#'   \item{Soil_Available_N_mg_kg}{Available soil nitrogen (mg/kg).}
#'   \item{Sugarcane_Yield_t_ha}{Sugarcane yield (t/ha).}
#' }
#' @source Simulated by the package author; the values are not field observations.
#'   The data are released with the package under the package license.
#' @examples
#' data(sugarcane_sim)
#' str(sugarcane_sim)
#' bg_validate(sugarcane_sim, "Sugarcane_Yield_t_ha",
#'             c("Soil_Available_P_mg_kg", "Soil_Available_K_mg_kg"))
"sugarcane_sim"

