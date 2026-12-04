#' Synthetic survey for examples
#'
#' A made-up survey of 64 points on an 8 x 8 grid, used by the help-page
#' examples. The values come from invented gradients plus random noise
#' (script: `data-raw/example_data.R` in the source repository). They are
#' not measurements, and the data contain no species records.
#'
#' @format A data frame with 64 rows and 15 columns:
#' \describe{
#'   \item{lat, lon}{Position, decimal degrees (WGS84).}
#'   \item{date, datetime}{Survey date and time (UTC), one point every 5 minutes.}
#'   \item{depth}{Depth, m.}
#'   \item{temperature}{Water temperature, degrees C.}
#'   \item{salinity}{Salinity, PSU.}
#'   \item{current_velocity}{Current speed, m/s.}
#'   \item{dissolved_oxygen}{Dissolved oxygen, mg/L.}
#'   \item{chlorophyll}{Chlorophyll a, ug/L.}
#'   \item{turbidity}{Turbidity, NTU.}
#'   \item{slope}{Seabed slope, degrees.}
#'   \item{substrate_hardness}{Hardness index, 0 (soft) to 1 (hard).}
#'   \item{substrate, substrate_hardness_class}{Substrate class from the
#'     hardness index: "soft", "sand", "mixed" or "hard".}
#' }
#' @seealso [example_tolerances]
#' @examples
#' head(example_survey)
"example_survey"

#' Tolerance table for a fictitious species
#'
#' A minimal tolerance list in the format species packages supply, used by
#' the help-page examples. The species and its values are invented.
#'
#' @format A list with elements `latin_name`, `common_name`, `data_quality`,
#'   `note`, `exclusions` (hard limits for temperature, salinity and dissolved
#'   oxygen),
#'   `scored` (six scored variables, including a categorical substrate score)
#'   and `seasonal_overrides` (empty).
#' @seealso [example_survey], [predict_suitability()]
#' @examples
#' names(example_tolerances$scored)
#' res <- predict_suitability(example_survey, example_tolerances,
#'                            contours = FALSE)
#' table(res$suitability_class)
"example_tolerances"
