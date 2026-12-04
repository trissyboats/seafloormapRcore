#' seafloormapRcore: Shared Engine for Sessile Marine Species Suitability Mapping
#'
#' @description
#' `seafloormapRcore` provides the species-agnostic engine that powers the
#' `seafloormapR` family of habitat-suitability packages -- `oystermapR`,
#' `musselmapR`, `clammapR`, `scallopmapR`, and forthcoming siblings for
#' barnacles, pen shells, reef-building polychaetes, seagrass, mangroves,
#' kelp, corals, and more.
#'
#' Each species package supplies its own tolerance lookup table and a thin
#' `predict_<species>()` wrapper. The heavy lifting -- exclusion checks,
#' rank-reciprocal weighted scoring, seasonal overrides, Bayesian tolerance updating,
#' wave/sediment/dispersal modules, validation, GeoTIFF export -- lives here.
#'
#' Users normally do not call `seafloormapRcore` directly. Use the species
#' package matching your taxon, or `SeafloorSpeciesmapR` for cross-species
#' comparisons.
#'
#' @section Engine entry point:
#' [predict_suitability()] runs the full pipeline given a tolerance list and
#' a survey dataframe. Species packages call this internally.
#'
#' @keywords internal
#' @importFrom dplyr case_when recode filter coalesce full_join group_by summarise mutate select left_join across all_of first n
#' @importFrom cli cli_inform cli_warn cli_abort cli_h2 cli_h3 cli_rule cli_code
#' @importFrom rlang `%||%`
#' @importFrom utils read.csv browseURL
#' @importFrom stats sd quantile median rnorm lm coef var predict complete.cases dnorm optim runif
#' @importFrom tools file_ext
"_PACKAGE"

utils::globalVariables(c(
  "lat_bin", "lon_bin", "._lat_bin", "._lon_bin",
  "lat", "lon", "date", "n_obs", "min_obs", "spatial_res",
  "suitability", "suitability_class", "presence",
  "fold_id", "block_id", "block_row", "block_col",
  "cluster_id", "cluster_size", "gap_m",
  "larval_cluster_id", "larval_cluster_size",
  "source_quality_score", "nearest_source_km",
  "survey_name", "mean_suit", "n_sites",
  "variable", "importance", "score_drop",
  "season", "weight_summer",
  ".data",
  "gps_lat", "gps_lon", "date_str", "spd_clean",
  "tau", "n_ensembles", "current_velocity",
  "lat_src", "lon_src", "temperature_src", "pressure_src",
  "setNames"
))
