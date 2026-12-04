#' Reduce lake depths with one water-level offset per survey date
#'
#' @description
#' `depth_reduced = depth - offset_m`, where `offset_m` is how far the water
#' surface stood **above** your reference level on the survey date (negative if
#' below it). Negative reduced depths (ground above the reference) are kept.
#'
#' @param df A data frame with a depth column, and a date or time column unless
#'   `offsets` is a single number.
#' @param offsets Either one number for the whole survey, or a data frame with
#'   `date` (`Date` or `"YYYY-MM-DD"`) and `offset_m`, one row per survey date.
#'   Every date in `df` needs exactly one row.
#' @param datetime_col,depth_col Column names.
#' @param tz Timezone in which survey dates are reckoned, and in which
#'   timestamps without an offset are read.
#' @param keep_raw Keep the input depths in `depth_raw_m`.
#' @return `df` with reduced depths and `water_level_offset_m`;
#'   `attr(, "vertical")` records what was done.
#' @examples
#' survey <- data.frame(
#'   depth = c(5, 5, 5),
#'   date  = c("2026-06-01 09:00", "2026-06-01 15:00", "2026-07-15 10:00")
#' )
#' levels <- data.frame(date = c("2026-06-01", "2026-07-15"),
#'                      offset_m = c(0.40, -0.25))
#' apply_water_level(survey, levels)
#' @export
apply_water_level <- function(df, offsets, datetime_col = "date",
                              depth_col = "depth", tz = "UTC", keep_raw = TRUE) {
  if (!is.data.frame(df) || !depth_col %in% names(df)) {
    cli::cli_abort("{.arg df} must be a data frame with a {.val {depth_col}} column.")
  }
  if (is.numeric(offsets)) {
    if (length(offsets) != 1L || !is.finite(offsets)) {
      cli::cli_abort("A numeric {.arg offsets} must be one finite number.")
    }
    each <- rep(offsets, nrow(df))
    table <- data.frame(date = NA_character_, offset_m = offsets)
  } else {
    if (!is.data.frame(offsets) || !all(c("date", "offset_m") %in% names(offsets))) {
      cli::cli_abort("{.arg offsets} needs columns {.field date} and {.field offset_m}.")
    }
    if (!is.numeric(offsets$offset_m) || any(!is.finite(offsets$offset_m))) {
      cli::cli_abort("Every {.field offset_m} must be a finite number.")
    }
    key <- as.character(as.Date(as.character(offsets$date)))
    if (anyDuplicated(key)) {
      cli::cli_abort("A survey date is listed more than once in {.arg offsets}.")
    }
    if (!datetime_col %in% names(df)) {
      cli::cli_abort("{.arg df} has no {.val {datetime_col}} column to take survey dates from.")
    }
    parsed <- .parse_survey_time(df[[datetime_col]], tz = tz)$time
    if (anyNA(parsed)) {
      cli::cli_abort("{sum(is.na(parsed))} row{?s} have no readable date or time.")
    }
    day <- format(parsed, "%Y-%m-%d", tz = tz)
    missing <- setdiff(unique(day), key)
    if (length(missing)) {
      cli::cli_abort("No water-level offset for survey date{?s} {.val {missing}}.")
    }
    each <- offsets$offset_m[match(day, key)]
    table <- data.frame(date = key, offset_m = offsets$offset_m)
  }
  if (keep_raw) df$depth_raw_m <- df[[depth_col]]
  df[[depth_col]] <- df[[depth_col]] - each
  df$water_level_offset_m <- each
  attr(df, "vertical") <- list(method = "water_level", offsets = table, tz = tz)
  df
}


#' Predict tide height relative to mean sea level
#'
#' @description
#' Two sources:
#' * **`"pytmd"`**: the 'Python' package 'pyTMD' with a global model (EOT20 by
#'   default; CC BY 4.0, \doi{10.17882/79489}), evaluated at each point. Used
#'   only if 'pyTMD' imports in `python` and the model folder exists. The call
#'   has not yet been run against a real 'pyTMD' installation.
#' * **`"harmonic"`**: the built-in tide gauge constants (see
#'   [auto_tidal_correct()] for their source, coverage and measured accuracy),
#'   from the gauge nearest the middle of the points.
#'
#' `"auto"` uses 'pyTMD' when it can and otherwise the gauges, saying which.
#' Both give astronomical tide only: wind and air pressure are not included.
#'
#' @param time `POSIXct` vector, or strings read as in [auto_tidal_correct()].
#' @param lat,lon Positions, one value or one per time.
#' @param method `"auto"`, `"pytmd"` or `"harmonic"`.
#' @param model,directory 'pyTMD' model name and model folder.
#' @param python 'Python' to run. Default: option `seafloormapRcore.python`,
#'   then environment variable `SEAFLOORMAP_PYTHON`, then `python3`.
#' @param cutoff_km How far 'pyTMD' may extrapolate from its nearest sea cell.
#' @param max_gauge_km Farthest gauge accepted by the harmonic method.
#' @param port_override Your own station, as in [auto_tidal_correct()].
#' @param tz Timezone for time strings without an offset.
#' @return A data frame with `time` and `tide_msl_m`; `attr(, "vertical")`
#'   records the method, model or station, and distance.
#' @examples
#' # Offline harmonic prediction from the nearest bundled tide gauge (Dover)
#' times <- as.POSIXct(c("2024-06-01 06:00", "2024-06-01 12:00"), tz = "UTC")
#' tide_heights(times, lat = 51.1, lon = 1.3, method = "harmonic")
#' @export
tide_heights <- function(time, lat, lon, method = c("auto", "pytmd", "harmonic"),
                         model = "EOT20",
                         directory = path.expand("~/.cache/pytmd"),
                         python = NULL, cutoff_km = 10, max_gauge_km = 75,
                         port_override = NULL, tz = "UTC") {
  method <- match.arg(method)
  parsed <- .parse_survey_time(time, tz = tz)$time
  n <- length(parsed)
  if (n == 0L || anyNA(parsed)) {
    cli::cli_abort("Every point needs a readable time to predict the tide.")
  }
  lat <- rep_len(lat, n); lon <- rep_len(lon, n)
  if (any(!is.finite(lat) | !is.finite(lon))) {
    cli::cli_abort("Every point needs a position to predict the tide.")
  }

  if (method != "harmonic" && is.null(port_override)) {
    got <- .pytmd_tide(parsed, lat, lon, model, directory, python, cutoff_km)
    if (is.numeric(got)) {
      out <- data.frame(time = parsed, tide_msl_m = got)
      attr(out, "vertical") <- list(method = "pytmd", model = model,
                                    cutoff_km = cutoff_km)
      return(out)
    }
    if (method == "pytmd") cli::cli_abort("pyTMD could not predict the tide: {got}")
    if (attr(got, "available")) {
      cli::cli_warn("pyTMD failed ({got}); using the built-in harmonic gauges instead.")
    } else {
      cli::cli_inform("pyTMD is not available ({got}); using the harmonic gauges.")
    }
  } else if (method == "pytmd") {
    cli::cli_abort("{.arg port_override} is for the harmonic method, not pyTMD.")
  }

  if (!is.null(port_override)) {
    port <- .validate_port_override(port_override)
    name <- port$name
  } else {
    away <- vapply(.harmonic_ports, function(p) {
      .haversine_km(stats::median(lat), stats::median(lon), p$lat, p$lon)
    }, numeric(1))
    if (min(away) > max_gauge_km) {
      cli::cli_abort(c(
        "No built-in tide gauge within {max_gauge_km} km (nearest: {round(min(away))} km).",
        "i" = "Supply {.arg port_override}, tide heights of your own, or install pyTMD."))
    }
    name <- names(which.min(away))
    port <- .harmonic_ports[[name]]
  }
  distance <- max(.haversine_km(lat, lon, port$lat, port$lon))
  out <- data.frame(time = parsed,
                    tide_msl_m = .predict_harmonic_heights(parsed, port) - port$Z0)
  attr(out, "vertical") <- list(method = "harmonic", station = name,
                                farthest_point_km = round(distance, 1))
  out
}


# Tide above mean sea level from pyTMD, or a string saying why not, with
# attribute `available` (FALSE if pyTMD or the model is not there at all).
#' @keywords internal
#' @noRd
.pytmd_tide <- function(time, lat, lon, model, directory, python, cutoff_km) {
  no <- function(why, available) structure(why, available = available)
  if (is.null(python)) {
    python <- getOption("seafloormapRcore.python",
                        Sys.getenv("SEAFLOORMAP_PYTHON", unname(Sys.which("python3"))))
  }
  if (!nzchar(python) || !nzchar(Sys.which(python))) return(no("no Python found", FALSE))
  can <- suppressWarnings(system2(python, c("-c", shQuote("import pyTMD.compute")),
                                  stdout = FALSE, stderr = FALSE))
  if (!identical(as.integer(can), 0L)) return(no("pyTMD does not import", FALSE))
  if (!dir.exists(file.path(directory, model))) {
    return(no(sprintf("no %s model folder in %s", model, directory), FALSE))
  }
  script <- system.file("python", "tide_pytmd.py", package = "seafloormapRcore")
  if (!nzchar(script)) return(no("the pyTMD script is missing", FALSE))
  src <- tempfile(fileext = ".csv"); dst <- tempfile(fileext = ".csv")
  on.exit(unlink(c(src, dst)))
  utils::write.csv(data.frame(
    lat = sprintf("%.8f", lat), lon = sprintf("%.8f", lon),
    utc = format(time, "%Y-%m-%dT%H:%M:%OS3", tz = "UTC")),
    src, row.names = FALSE, quote = FALSE)
  said <- suppressWarnings(system2(
    python, shQuote(c(script, src, dst, model, directory, cutoff_km)),
    stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(said, "status")) || !file.exists(dst)) {
    return(no(paste(utils::tail(said, 1L), collapse = " "), TRUE))
  }
  value <- suppressWarnings(as.numeric(utils::read.csv(dst)$tide_m))
  if (length(value) != length(time) || any(!is.finite(value))) {
    return(no("the model does not cover every point", TRUE))
  }
  value
}


#' Reduce coastal depths for the tide
#'
#' @description
#' `depth_reduced = depth - (tide_msl_m + msl_above_datum_m)`: the height of the
#' water surface above the chosen datum, at the time and place of each reading,
#' is taken off. With `msl_above_datum_m = 0` depths are below **mean sea
#' level**, whichever tide source is used, so surveys processed either way share
#' a reference. To reduce to another datum, give the height of mean sea level
#' above it, from an official source for your site. Negative reduced depths
#' (ground above the datum) are kept. It stops, rather than return unreduced
#' depths, if the tide cannot be predicted.
#'
#' @inheritParams tide_heights
#' @param df A data frame with depth, time and position columns.
#' @param datetime_col,depth_col,lat_col,lon_col Column names.
#' @param msl_above_datum_m Height of mean sea level above your datum, metres.
#' @param keep_raw Keep the input depths in `depth_raw_m`.
#' @param ... Passed to [tide_heights()].
#' @return `df` with reduced depths and `tide_msl_m`; `attr(, "vertical")`
#'   records what was done.
#' @examples
#' survey <- data.frame(lat = 51.1, lon = 1.3, depth = c(8, 8),
#'                      date = c("2024-06-01 06:00", "2024-06-01 12:00"))
#' reduce_tide(survey, method = "harmonic")
#' @export
reduce_tide <- function(df, datetime_col = "date", depth_col = "depth",
                        lat_col = "lat", lon_col = "lon", msl_above_datum_m = 0,
                        keep_raw = TRUE, ...) {
  need <- c(datetime_col, depth_col, lat_col, lon_col)
  if (!is.data.frame(df) || !all(need %in% names(df))) {
    cli::cli_abort("{.arg df} needs columns {.val {need}}.")
  }
  if (!is.numeric(msl_above_datum_m) || length(msl_above_datum_m) != 1L ||
      !is.finite(msl_above_datum_m)) {
    cli::cli_abort("{.arg msl_above_datum_m} must be one number.")
  }
  tide <- tide_heights(df[[datetime_col]], df[[lat_col]], df[[lon_col]], ...)
  if (keep_raw) df$depth_raw_m <- df[[depth_col]]
  df[[depth_col]] <- df[[depth_col]] - (tide$tide_msl_m + msl_above_datum_m)
  df$tide_msl_m <- tide$tide_msl_m
  attr(df, "vertical") <- c(attr(tide, "vertical"),
                            list(msl_above_datum_m = msl_above_datum_m))
  df
}
