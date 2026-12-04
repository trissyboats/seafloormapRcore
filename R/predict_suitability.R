#' Predict habitat suitability from environmental survey data (engine)
#'
#' @description
#' The species-agnostic engine that powers `musselmapR`, `clammapR`,
#' `scallopmapR`, `oystermapR`, and the rest of the `seafloormapR` family.
#' Accepts a tabular dataset of environmental measurements and a tolerance
#' list, applies exclusion + weighted scoring, and returns a scored
#' dataframe with optional GeoTIFF heatmap export for QGIS.
#'
#' Species packages typically wrap this with a thin `predict_<species>()`
#' that resolves the species key locally and forwards the tolerance list.
#'
#' @param data A dataframe or a path to a CSV file. Must contain
#'   coordinate columns (lat/lon, latitude/longitude, x/y) and ideally a
#'   date column. Environmental columns are matched case-insensitively.
#' @param tolerances A species tolerance list (output of
#'   `get_species_tolerances()` from any sibling package).
#' @param species Character. Species key, used only for messaging and the
#'   default GeoTIFF filename.
#' @param output_geotiff Logical or character. `TRUE` writes
#'   `<species>_suitability.tif` to `getwd()`. A character string is used as
#'   the file path. `FALSE` (default) suppresses raster export.
#' @param resolution Numeric. Raster cell size in degrees (default 0.0002,
#'   approx. 22 m at mid-latitudes).
#' @param contours Logical. Compute and embed contour lines (default `TRUE`).
#' @param verbose Logical. Print per-variable scoring summary.
#'
#' @param weighting Character. How per-variable scores are combined.
#'   `"rank"` (default) weights by `1 / rank`, normalised over the variables
#'   present in the data -- the existing behaviour, unchanged. `"evidence"`
#'   weights by `prior * reliability * spread` (see [evidence_weights()]) and
#'   carries the coverage of the species' evidence base on the result instead
#'   of renormalising it away.
#'
#' @param reliability Named numeric vector, one entry per scored layer, from
#'   [reliability_from_replicates()] or [reliability_from_perturbation()].
#'   Required when `weighting = "evidence"`; a layer with no measured
#'   reliability receives no weight rather than a default one.
#'
#' @param confidence Optional numeric vector of per-location confidence on
#'   \[0, 1\], one per row, typically from [confidence_score()]. When `NULL`
#'   and `weighting = "evidence"`, it defaults to the share of the evidence
#'   weight observed at each location. A `confidence` column is returned
#'   either way.
#'
#' @param confidence_floor Numeric, default `0.5`. Locations below this are
#'   classified `"Insufficient data"` rather than given a class.
#'
#' @param assigned,aliases,observed,attempted_failed Passed to
#'   [evidence_suitability()]. See [evidence_weights()] and
#'   [evidence_coverage()].
#'
#' @return Invisibly returns a dataframe with columns: original inputs plus
#'   `season`, `excluded`, `exclusion_reason`, `suitability`,
#'   `suitability_class`, and `score_<variable>` components.
#'
#'   Under `weighting = "evidence"` the result additionally carries
#'   `suitability_rank` / `suitability_class_rank` (what rank weighting would
#'   have returned), `confidence`, the further class value
#'   `"Insufficient data"`, and the attributes `"evidence_weights"` and
#'   `"evidence_coverage"` -- render those with [weight_table_md()].
#'
#' @seealso [evidence_weights()], [evidence_coverage()], [confidence_score()],
#'   [weight_table_md()]
#'
#' @examples
#' # Species packages supply full tolerance lists; this one is minimal.
#' tol <- list(
#'   latin_name  = "Exemplum exemplum",
#'   exclusions  = list(temperature = list(min = 2, max = 26)),
#'   scored = list(
#'     temperature = list(rank = 1, type = "optimal_range",
#'                        optimal_min = 12, optimal_max = 20,
#'                        acceptable_min = 5, acceptable_max = 26),
#'     salinity    = list(rank = 2, type = "optimal_range",
#'                        optimal_min = 25, optimal_max = 35,
#'                        acceptable_min = 15, acceptable_max = 40)
#'   ),
#'   seasonal_overrides = list()
#' )
#' survey <- data.frame(
#'   lat = c(50.30, 50.31, 50.32), lon = c(-4.15, -4.16, -4.17),
#'   date = "2024-06-01",
#'   temperature = c(15, 24, 29), salinity = c(33, 30, 34)
#' )
#' res <- predict_suitability(survey, tol, species = "example",
#'                            contours = FALSE)
#' res[, c("temperature", "excluded", "suitability", "suitability_class")]
#'
#' @export
predict_suitability <- function(data,
                                tolerances,
                                species        = NULL,
                                output_geotiff = FALSE,
                                resolution     = 0.0002,
                                contours       = TRUE,
                                verbose        = FALSE,
                                weighting        = c("rank", "evidence"),
                                reliability      = NULL,
                                confidence       = NULL,
                                confidence_floor = 0.5,
                                assigned         = NULL,
                                aliases          = NULL,
                                observed         = NULL,
                                attempted_failed = NULL) {

  weighting <- match.arg(weighting)

  if (is.character(data) && length(data) == 1 && file.exists(data)) {
    cli::cli_inform("Reading data from {.file {data}}")
    df <- utils::read.csv(data, stringsAsFactors = FALSE)
  } else if (is.data.frame(data)) {
    df <- data
  } else {
    cli::cli_abort(c(
      "{.arg data} must be a dataframe or a valid path to a CSV file.",
      "x" = "Got: {.cls {class(data)}}"
    ))
  }

  if (!is.list(tolerances) || is.null(tolerances$latin_name)) {
    cli::cli_abort(c(
      "{.arg tolerances} must be a species tolerance list.",
      "i" = "Get one with {.fn get_species_tolerances} from a sibling package."
    ))
  }

  cli::cli_inform("Processing {nrow(df)} location{?s} for {.val {tolerances$latin_name}}...")

  species_key <- species %||% tolower(gsub(" ", "_", tolerances$latin_name))
  tolerances  <- .apply_bayesian_update(tolerances, species_key)
  cli::cli_inform("Species: {tolerances$latin_name} ({tolerances$common_name})")

  df <- .standardise_coords(df)
  na_coords <- is.na(df$lat) | is.na(df$lon)
  if (any(na_coords)) {
    cli::cli_warn(c("!" = "{sum(na_coords)} row{?s} dropped: missing lat/lon."))
    df <- df[!na_coords, ]
  }

  date_col <- .find_col_any(df, c("date", "datetime", "timestamp"))
  if (!is.null(date_col)) {
    df <- add_season_column(df, date_col = date_col, lat_col = "lat")
    cli::cli_inform("Season detected from {.val {date_col}} + latitude.")
  } else {
    cli::cli_warn("No date column found - seasonal exclusions skipped.")
    df$season <- NA_character_
  }

  df <- check_exclusions(df, tolerances)
  df <- score_locations(df, tolerances, verbose = verbose)

  # Re-weight on measured evidence, if asked. The curves above are untouched;
  # only the weights change, and the share of the species' evidence base the
  # survey actually observed is carried on the result rather than renormalised
  # away.
  if (weighting == "evidence") {
    df <- .apply_evidence_weighting(
      df,
      tolerances       = tolerances,
      reliability      = reliability,
      confidence       = confidence,
      confidence_floor = confidence_floor,
      assigned         = assigned,
      aliases          = aliases,
      observed         = observed,
      attempted_failed = attempted_failed
    )
  }

  if (!isFALSE(output_geotiff)) {
    tif_path <- if (isTRUE(output_geotiff)) {
      file.path(getwd(),
                paste0(gsub(" ", "_", tolower(tolerances$latin_name)),
                       "_suitability.tif"))
    } else {
      as.character(output_geotiff)
    }
    export_geotiff(df, tif_path, resolution = resolution, contours = contours)
  }

  cli::cli_h2("seafloormapRcore - Results Summary")
  cli::cli_inform(c(
    "Species:   {tolerances$latin_name}",
    "Locations: {nrow(df)}",
    "Excluded:  {sum(df$excluded, na.rm = TRUE)} ({round(mean(df$excluded, na.rm=TRUE)*100,1)}%)",
    "Mean suitability (non-excluded): {round(mean(df$suitability[!df$excluded], na.rm=TRUE), 3)}"
  ))

  class_tbl <- table(df$suitability_class)
  for (cls in c("High", "Moderate", "Low", "Very Low", "Excluded",
                "Insufficient data")) {
    n <- class_tbl[cls]
    n <- if (length(n) == 0L || is.na(n)) 0L else as.integer(n)
    if (cls == "Insufficient data" && n == 0L) next
    cli::cli_inform("  {cls}: {n}")
  }

  cli::cli_h3("Top Introduction Sites")
  top_sites <- .top_introduction_sites(df)
  if (is.null(top_sites) || nrow(top_sites) == 0) {
    cli::cli_inform("  No sites above suitability threshold found.")
  } else {
    for (i in seq_len(nrow(top_sites))) {
      s <- top_sites[i, ]
      cli::cli_inform(
        "  {i}. ({round(s$lat,5)}, {round(s$lon,5)})  score={round(s$suitability,3)} ({s$suitability_class})  patch ~{s$patch_radius_m} m"
      )
    }
  }

  invisible(df)
}


# ---- Evidence weighting ------------------------------------------------------

#' Apply evidence weighting to an already-scored dataframe
#'
#' @description
#' Internal worker behind `predict_suitability(weighting = "evidence")`. Keeps the
#' rank-weighted result alongside the evidence-weighted one, promotes the
#' evidence result into the canonical `suitability` / `suitability_class`
#' columns so that every downstream consumer (GeoTIFF export, `area_summary()`,
#' reports) sees the mode that was asked for, and re-attaches the weight table
#' and coverage ledger.
#'
#' Excluded locations keep their exclusion: a hard threshold breach is not
#' something a change of weighting can rescue.
#'
#' @param df Dataframe from [score_locations()].
#' @param tolerances Species tolerance list.
#' @param reliability,confidence,confidence_floor,assigned,aliases,observed,attempted_failed
#'   As documented in [predict_suitability()].
#' @return `df` with evidence columns and the two evidence attributes.
#' @keywords internal
.apply_evidence_weighting <- function(df,
                                      tolerances,
                                      reliability      = NULL,
                                      confidence       = NULL,
                                      confidence_floor = 0.5,
                                      assigned         = NULL,
                                      aliases          = NULL,
                                      observed         = NULL,
                                      attempted_failed = NULL) {

  if (is.null(reliability) || length(reliability) == 0) {
    cli::cli_abort(c(
      "{.arg reliability} is required when {.code weighting = \"evidence\"}.",
      "i" = "Measure it with {.fn reliability_from_replicates} where the survey has repeat coverage, or {.fn reliability_from_perturbation} where it does not.",
      "i" = "Nothing enters the score on the strength of an argument alone, so there is no default to fall back on."
    ))
  }
  if (is.null(names(reliability)) || any(!nzchar(names(reliability)))) {
    cli::cli_abort("{.arg reliability} must be a {.emph named} numeric vector, one entry per layer.")
  }

  # Keep what rank weighting said, so the two can be compared directly.
  df$suitability_rank       <- df$suitability
  df$suitability_class_rank <- df$suitability_class

  df <- evidence_suitability(
    df,
    tolerances       = tolerances,
    reliability      = reliability,
    confidence       = confidence,
    confidence_floor = confidence_floor,
    assigned         = assigned,
    aliases          = aliases,
    observed         = observed,
    attempted_failed = attempted_failed
  )

  ew  <- attr(df, "evidence_weights")
  cov <- attr(df, "evidence_coverage")

  excl <- as.logical(df$excluded)
  excl[is.na(excl)] <- FALSE

  # Default confidence: the share of the evidence weight actually present at
  # each location. It needs no assumption beyond the weights themselves --
  # it is already what evidence_suitability() divided by. Hard-excluded
  # locations have no scores to support, so they get no confidence figure and
  # are not counted against the floor; their exclusion stands on its own.
  if (is.null(confidence)) {
    df$confidence <- .evidence_row_support(df, ew$weights)
    df$confidence[excl] <- NA_real_

    cls    <- df$suitability_class_evidence
    below  <- !excl & (!is.finite(df$confidence) |
                         df$confidence < confidence_floor)
    cls[below] <- "Insufficient data"
    df$suitability_class_evidence <- cls

    n_ins <- sum(below, na.rm = TRUE)
    if (n_ins > 0) {
      cli::cli_inform(c(
        "i" = "{n_ins} location{?s} below the confidence floor of {confidence_floor} {?is/are} returned as {.val Insufficient data} rather than given a class.",
        " " = "Confidence here is the share of the evidence weight observed at that location; supply {.arg confidence} to use a measured one instead."
      ))
    }
  }

  # Promote the evidence result into the canonical columns.
  df$suitability       <- df$suitability_evidence
  df$suitability_class <- df$suitability_class_evidence

  df$suitability[excl]       <- 0
  df$suitability_class[excl] <- "Excluded"

  attr(df, "evidence_weights")  <- ew
  attr(df, "evidence_coverage") <- cov
  attr(df, "weighting")         <- "evidence"
  df
}


#' Share of the evidence weight observed at each location
#'
#' @param df Dataframe carrying `score_<layer>` columns.
#' @param weights Named numeric vector of evidence weights.
#' @return Numeric vector on \[0, 1\], one value per row.
#' @keywords internal
.evidence_row_support <- function(df, weights) {
  support <- rep(0, nrow(df))
  total   <- 0
  for (layer in names(weights)) {
    w <- weights[[layer]]
    total <- total + w
    col <- paste0("score_", layer)
    if (!col %in% names(df)) next
    support <- support + w * is.finite(df[[col]])
  }
  if (total <= 0) return(rep(NA_real_, nrow(df)))
  support / total
}

# ---- Internal helpers (lifted from oystermapR predict_oyster) --------------

#' @keywords internal
.standardise_coords <- function(df) {
  lwr <- tolower(names(df))
  lon_idx <- which(lwr %in% c("lon", "lng", "longitude", "x"))[1]
  lat_idx <- which(lwr %in% c("lat", "latitude", "y"))[1]
  if (is.na(lat_idx) || is.na(lon_idx)) {
    cli::cli_abort(c(
      "Could not find coordinate columns.",
      "i" = "Include {.val lat} (or latitude/y) and {.val lon} (or lng/longitude/x)."
    ))
  }
  names(df)[lon_idx] <- "lon"
  names(df)[lat_idx] <- "lat"
  df
}

#' @keywords internal
.find_col_any <- function(df, candidates) {
  lwr <- tolower(names(df))
  idx <- which(lwr %in% tolower(candidates))
  if (length(idx) == 0) return(NULL)
  names(df)[idx[1]]
}

#' @keywords internal
.top_introduction_sites <- function(df,
                                    n                = 5L,
                                    min_suitability  = 0.40,
                                    min_spacing_deg  = 0.002,
                                    patch_search_deg = 0.005,
                                    spatial_res      = 4L) {
  if (!"excluded" %in% names(df)) df$excluded <- FALSE
  df$excluded <- as.logical(df$excluded)
  df$excluded[is.na(df$excluded)] <- FALSE

  # A location the model declined to classify cannot be recommended as a site.
  insufficient <- rep(FALSE, nrow(df))
  if ("suitability_class" %in% names(df)) {
    insufficient <- !is.na(df$suitability_class) &
      df$suitability_class == "Insufficient data"
  }

  pool <- df[!df$excluded & !insufficient & !is.na(df$suitability) &
               df$suitability >= min_suitability, ]
  if (nrow(pool) == 0) return(NULL)
  pool <- pool[order(-pool$suitability), ]

  selected  <- vector("list", n)
  remaining <- pool
  n_found   <- 0L
  while (n_found < n && nrow(remaining) > 0) {
    top <- remaining[1L, , drop = FALSE]
    n_found <- n_found + 1L
    selected[[n_found]] <- top
    dx <- remaining$lon - top$lon
    dy <- remaining$lat - top$lat
    far <- sqrt(dx^2 + dy^2) > min_spacing_deg
    remaining <- remaining[far, ]
  }
  if (n_found == 0L) return(NULL)
  sites <- do.call(rbind, selected[seq_len(n_found)])

  cell_m       <- (10^(-spatial_res)) * 111000
  cell_area_m2 <- cell_m^2
  sites$patch_radius_m <- vapply(seq_len(nrow(sites)), function(i) {
    dx <- pool$lon - sites$lon[i]
    dy <- pool$lat - sites$lat[i]
    n_nearby <- sum(sqrt(dx^2 + dy^2) <= patch_search_deg)
    round(sqrt(n_nearby * cell_area_m2 / pi))
  }, numeric(1L))

  keep <- intersect(c("lat", "lon", "suitability", "suitability_class",
                      "patch_radius_m", "depth", "temperature", "salinity",
                      "current_velocity", "substrate_hardness"),
                    names(sites))
  sites[, keep, drop = FALSE]
}
