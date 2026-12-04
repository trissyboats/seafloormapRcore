#' Check exclusion criteria for all rows in a dataset
#'
#' @description
#' Applies hard-stop exclusion criteria for a given species tolerance profile.
#' Any location that violates one or more exclusion rules receives a flag and
#' is removed from the suitability scoring pipeline.
#'
#' Exclusion factors checked (where data columns are present and the species
#' tolerance spec defines the criterion):
#' - General water-temperature range
#' - Season-specific temperature floors/ceilings (requires `season` column)
#' - Salinity (with temperature-dependent minimum)
#' - Dissolved oxygen (hypoxia threshold)
#' - Air temperature minimum (freeze tolerance for emersed intertidal species)
#' - Tidal inundation envelope (computed from elevation + tidal range if missing)
#' - PAR compensation point (computed from surface PAR + Kd + depth if missing)
#' - Aragonite saturation (Omega_ar undersaturation for shell-forming species)
#' - Organic pollution (numeric concentration or logical flag)
#' - Wave exposure (structural failure / dislodgement threshold), and a
#'   minimum significant wave height (`min_hs_m`) for exposure-obligate species
#' - Any other key in `tolerances$exclusions` (for example `ph`, `calcium`,
#'   `ammonia`, `depth`, `host_fish_present`, `sediment_type`), applied to the
#'   column of the same name: `min` / `max` numeric limits, `required = TRUE`
#'   for a logical or 0/1 column, `excluded` for a vector of categories, and
#'   `active = TRUE` to exclude every site (e.g. a harvest closure in force).
#'   `water_temperature` is read as the general temperature limit when no
#'   `temperature` limit is given.
#'
#' @param df A dataframe. Must contain at minimum a subset of the standard
#'   column names (see **Column Naming** below). Any exclusion factor for
#'   which no column is present is silently skipped with a warning.
#' @param tolerances A species tolerance list as returned by
#'   `get_species_tolerances()`.
#'
#' @section Column Naming:
#' The function recognises these column names (case-insensitive):
#' | Variable              | Expected column name(s)          |
#' |-----------------------|----------------------------------|
#' | Temperature           | `temperature`, `temp`, `temp_c`, `water_temperature` |
#' | Salinity              | `salinity`, `sal`                |
#' | Dissolved oxygen      | `dissolved_oxygen`, `do`, `do_mgl` |
#' | Season                | `season` (auto-added by [add_season_column()]) |
#'
#' @return The input dataframe with two additional columns:
#'   - `excluded`: logical -- `TRUE` if the location fails any exclusion criterion.
#'   - `exclusion_reason`: character -- semicolon-separated list of failed criteria,
#'     or `NA` if not excluded.
#'
#' @export
#' @examples
#' # A minimal tolerance list; species packages supply full ones via
#' # their own get_species_tolerances().
#' tol <- list(exclusions = list(
#'   temperature      = list(min = 2, max = 28),
#'   salinity         = list(min = 15, max = 40),
#'   dissolved_oxygen = list(min = 3)
#' ))
#' df <- data.frame(
#'   lat = c(51.5, 51.6), lon = c(-2.5, -2.6),
#'   temperature = c(8, 30), salinity = c(28, 33), dissolved_oxygen = c(7, 6)
#' )
#' check_exclusions(df, tol)
check_exclusions <- function(df, tolerances) {

  excl  <- tolerances$exclusions
  n     <- nrow(df)

  excluded <- rep(FALSE, n)
  reasons  <- vector("list", n)

  # A limit the species does not define means "no exclusion on that side".
  # Comparing against a missing limit (t < NULL) gives logical(0), and
  # `excluded | logical(0)` is logical(0): the whole vector collapsed and the
  # run died with "replacement has 0 rows". Freshwater mussels define no
  # temperature or salinity limits; seagrass defines no oxygen limit.
  .lim <- function(x) {
    v <- suppressWarnings(if (length(x) == 1L) as.numeric(x) else NA_real_)
    if (is.na(v)) NA_real_ else v
  }
  .lt <- function(v, lim) { l <- .lim(lim); if (is.na(l)) rep(FALSE, length(v)) else !is.na(v) & v < l }
  .gt <- function(v, lim) { l <- .lim(lim); if (is.na(l)) rep(FALSE, length(v)) else !is.na(v) & v > l }
  .defined <- function(...) any(!is.na(vapply(list(...), .lim, numeric(1))))

  # Helper: find a column by any of several candidate names (case-insensitive)
  .find_col <- function(candidates) {
    lower_names <- tolower(names(df))
    match_idx   <- which(lower_names %in% tolower(candidates))
    if (length(match_idx) == 0) return(NULL)
    names(df)[match_idx[1]]
  }

  # Some species packages spell a limit's field with its unit. These were
  # read only through R's partial matching of `$` (excl$x$min finding
  # `min_pct`); name them explicitly so the result does not depend on it.
  .alias_field <- function(key, field, alt) {
    if (is.list(excl[[key]]) && is.null(excl[[key]][[field]]) &&
        !is.null(excl[[key]][[alt]])) {
      excl[[key]][[field]] <<- excl[[key]][[alt]]
    }
  }
  .alias_field("tidal_inundation",     "min", "min_pct")
  .alias_field("tidal_inundation",     "max", "max_pct")
  .alias_field("par_compensation",     "min", "min_mol_m2_d")
  .alias_field("aragonite_saturation", "min", "min_omega_arag")

  # Some species packages name the general limit `water_temperature`
  wt_is_general <- is.null(excl$temperature) && !is.null(excl$water_temperature)
  if (wt_is_general) {
    excl$temperature <- excl$water_temperature
  }
  # Same as .find_col(), but the earliest candidate wins, not the earliest
  # column in the data
  .find_col_pref <- function(candidates) {
    for (cand in candidates) {
      hit <- .find_col(cand)
      if (!is.null(hit)) return(hit)
    }
    NULL
  }

  temp_col <- .find_col(c("temperature", "temp", "temp_c")) %||%
    .find_col(c("water_temperature", "water_temp"))
  sal_col  <- .find_col(c("salinity", "sal", "salinity_psu"))
  do_col   <- .find_col(c("dissolved_oxygen", "do", "do_mgl", "oxygen"))
  seas_col <- .find_col(c("season"))

  # ---- 1. General temperature range ------------------------------------------
  if (!is.null(temp_col)) {
    t <- df[[temp_col]]
    too_cold <- .lt(t, excl$temperature$min)
    too_hot  <- .gt(t, excl$temperature$max)

    excluded <- excluded | too_cold | too_hot
    reasons[too_cold] <- lapply(seq_len(n)[too_cold], function(i)
      c(reasons[[i]], sprintf("temp_too_cold (%.1f < %.1f\u00b0C)",
                              t[i], excl$temperature$min)))
    reasons[too_hot]  <- lapply(seq_len(n)[too_hot], function(i)
      c(reasons[[i]], sprintf("temp_too_hot (%.1f > %.1f\u00b0C)",
                              t[i], excl$temperature$max)))
  } else if (.defined(excl$temperature$min, excl$temperature$max)) {
    cli::cli_warn("No temperature column found; skipping general temperature exclusion.")
  }

  # ---- 2. Seasonal temperature checks -----------------------------------------
  if (!is.null(temp_col) && !is.null(seas_col)) {
    t    <- df[[temp_col]]
    seas <- tolower(df[[seas_col]])

    # Guard: only apply if the species actually defines a seasonal limit
    if (!is.null(excl$temperature_winter) && !is.null(excl$temperature_winter$min)) {
      winter_flag <- (seas == "winter") %in% TRUE & .lt(t, excl$temperature_winter$min)
      excluded <- excluded | winter_flag
      reasons[winter_flag] <- lapply(seq_len(n)[winter_flag], function(i)
        c(reasons[[i]], sprintf("winter_temp_too_cold (%.1f < %.1f\u00b0C)",
                                t[i], excl$temperature_winter$min)))
    }

    if (!is.null(excl$temperature_summer) && !is.null(excl$temperature_summer$max)) {
      summer_flag <- (seas == "summer") %in% TRUE & .gt(t, excl$temperature_summer$max)
      excluded <- excluded | summer_flag
      reasons[summer_flag] <- lapply(seq_len(n)[summer_flag], function(i)
        c(reasons[[i]], sprintf("summer_temp_too_hot (%.1f > %.1f\u00b0C)",
                                t[i], excl$temperature_summer$max)))
    }
  }

  # ---- 3. Salinity -----------------------------------------------------------
  s_cold <- .lim(excl$salinity$min_cold)
  s_warm <- .lim(excl$salinity$min_warm)
  s_pivt <- .lim(excl$salinity$temp_pivot)
  s_max  <- .lim(excl$salinity$max)
  if (!is.null(sal_col)) {
    s  <- df[[sal_col]]

    # Temperature-dependent minimum where the species defines one; a single
    # minimum applies as it stands; none means no lower limit.
    sal_min <- rep(NA_real_, n)
    if (!is.na(s_cold) || !is.na(s_warm)) {
      cold <- if (is.na(s_cold)) s_warm else s_cold
      warm <- if (is.na(s_warm)) s_cold else s_warm
      if (!is.null(temp_col) && !is.na(s_pivt)) {
        t       <- df[[temp_col]]
        sal_min <- ifelse(!is.na(t) & t > s_pivt, warm, cold)
      } else {
        sal_min <- rep(cold, n)
      }
    }

    sal_low  <- !is.na(s) & !is.na(sal_min) & s < sal_min
    sal_high <- .gt(s, excl$salinity$max)

    excluded <- excluded | sal_low | sal_high
    reasons[sal_low] <- lapply(seq_len(n)[sal_low], function(i)
      c(reasons[[i]], sprintf("salinity_too_low (%.1f < %.1f PSU)", s[i], sal_min[i])))
    reasons[sal_high] <- lapply(seq_len(n)[sal_high], function(i)
      c(reasons[[i]], sprintf("salinity_too_high (%.1f > %.0f PSU)", s[i], s_max)))
  } else if (.defined(s_cold, s_warm, s_max)) {
    cli::cli_warn("No salinity column found; skipping salinity exclusion.")
  }

  # ---- 4. Dissolved oxygen ---------------------------------------------------
  if (!is.null(do_col)) {
    do_vals  <- df[[do_col]]
    hypoxia  <- .lt(do_vals, excl$dissolved_oxygen$min)

    excluded <- excluded | hypoxia
    reasons[hypoxia] <- lapply(seq_len(n)[hypoxia], function(i)
      c(reasons[[i]], sprintf("hypoxia (%.2f < %.1f mg/L)",
                              do_vals[i], excl$dissolved_oxygen$min)))
  } else if (.defined(excl$dissolved_oxygen$min)) {
    cli::cli_warn("No dissolved oxygen column found; skipping oxygen exclusion.")
  }

  # ---- 5. Air-temperature freeze (intertidal / emersed species) -------------
  # Lethal aerial low-temperature threshold for mussels, oysters, marsh plants.
  if (!is.null(excl$air_temperature_min)) {
    air_col <- .find_col(c("air_temperature_min", "air_temp_min",
                           "aerial_temperature_min", "min_air_temp"))
    if (!is.null(air_col)) {
      a <- df[[air_col]]
      too_cold_air <- .lt(a, excl$air_temperature_min$min)
      excluded <- excluded | too_cold_air
      reasons[too_cold_air] <- lapply(seq_len(n)[too_cold_air], function(i)
        c(reasons[[i]], sprintf("air_temp_freeze (%.1f < %.1f\u00b0C)",
                                a[i], excl$air_temperature_min$min)))
    } else {
      cli::cli_warn("No air-temperature column found; skipping freeze exclusion.")
    }
  }

  # ---- 6. Tidal inundation envelope (intertidal species) --------------------
  # Hard min/max on fraction of time submerged. Computes from elevation_msl_m
  # + tidal_range when direct inundation_pct column is missing (sinusoidal
  # approximation: fraction submerged = 1 - acos(-elev/amp)/pi).
  if (!is.null(excl$tidal_inundation)) {
    inund_col  <- .find_col(c("inundation_pct", "inundation_fraction",
                              "tidal_inundation"))
    inund_vals <- if (!is.null(inund_col)) df[[inund_col]] else rep(NA_real_, n)
    missing_i  <- is.na(inund_vals)
    if (any(missing_i)) {
      elev_col <- .find_col(c("elevation_msl_m", "elevation",
                              "tidal_elevation"))
      tide_col <- .find_col(c("tidal_range", "tide_range", "mean_tidal_range"))
      if (!is.null(elev_col) && !is.null(tide_col)) {
        elev <- df[[elev_col]]
        trng <- df[[tide_col]]
        amp  <- trng / 2
        computed <- ifelse(!is.na(elev) & !is.na(trng) & trng > 0,
                    ifelse(elev <= -amp, 1.0,
                    ifelse(elev >=  amp, 0.0,
                           1 - acos(pmax(-1, pmin(1, -elev / amp))) / pi)),
                    NA_real_)
        inund_vals[missing_i] <- computed[missing_i]
      }
    }
    inund_min <- excl$tidal_inundation$min %||% 0
    inund_max <- excl$tidal_inundation$max %||% 1
    too_dry <- !is.na(inund_vals) & inund_vals < inund_min
    too_wet <- !is.na(inund_vals) & inund_vals > inund_max
    excluded <- excluded | too_dry | too_wet
    reasons[too_dry] <- lapply(seq_len(n)[too_dry], function(i)
      c(reasons[[i]], sprintf("too_emergent (inund=%.2f < %.2f)",
                              inund_vals[i], inund_min)))
    reasons[too_wet] <- lapply(seq_len(n)[too_wet], function(i)
      c(reasons[[i]], sprintf("too_submerged (inund=%.2f > %.2f)",
                              inund_vals[i], inund_max)))
  }

  # ---- 7. PAR compensation point (photosynthetic species) -------------------
  # Excludes locations where PAR-at-depth falls below the species compensation
  # point. Computes PAR from par_surface + Kd + depth when direct par column
  # is missing. Kd from Secchi (Poole-Atkins) or chl-a (Lee 2005) fallback.
  if (!is.null(excl$par_compensation)) {
    par_col  <- .find_col(c("par", "par_at_depth", "par_d"))
    par_vals <- if (!is.null(par_col)) df[[par_col]] else rep(NA_real_, n)
    missing_p <- is.na(par_vals)
    if (any(missing_p)) {
      par0_col   <- .find_col(c("par_surface", "par_0", "surface_par"))
      depth_col  <- .find_col(c("depth", "depth_m"))
      secchi_col <- .find_col(c("secchi_depth", "secchi", "secchi_m"))
      chla_col   <- .find_col(c("chlorophyll_a", "chla", "chl_a",
                                "chlorophyll"))
      par0 <- if (!is.null(par0_col))  df[[par0_col]]  else rep(NA_real_, n)
      dpth <- if (!is.null(depth_col)) df[[depth_col]] else rep(NA_real_, n)
      Kd <- rep(NA_real_, n)
      if (!is.null(secchi_col)) {
        s_v <- df[[secchi_col]]
        Kd  <- ifelse(!is.na(s_v) & s_v > 0, 1.7 / s_v, NA_real_)
      }
      if (!is.null(chla_col)) {
        c_v <- df[[chla_col]]
        Kd_chla <- ifelse(!is.na(c_v) & c_v > 0,
                          0.04 + 0.0518 * c_v^0.4282, NA_real_)
        Kd <- ifelse(is.na(Kd), Kd_chla, Kd)
      }
      computed <- ifelse(!is.na(par0) & !is.na(dpth) & !is.na(Kd),
                         par0 * exp(-Kd * dpth), NA_real_)
      par_vals[missing_p] <- computed[missing_p]
    }
    par_low <- .lt(par_vals, excl$par_compensation$min)
    excluded <- excluded | par_low
    reasons[par_low] <- lapply(seq_len(n)[par_low], function(i)
      c(reasons[[i]], sprintf("par_below_compensation (%.2f < %.2f mol m^-2 d^-1)",
                              par_vals[i], excl$par_compensation$min)))
  }

  # ---- 8. Aragonite saturation (shell-forming species) ----------------------
  # Undersaturated aragonite (Omega_ar < 1) is corrosive to calcified shells.
  if (!is.null(excl$aragonite_saturation)) {
    ar_col <- .find_col(c("aragonite_saturation", "omega_ar",
                          "omega_aragonite"))
    if (!is.null(ar_col)) {
      ar <- df[[ar_col]]
      omega_low <- .lt(ar, excl$aragonite_saturation$min)
      excluded <- excluded | omega_low
      reasons[omega_low] <- lapply(seq_len(n)[omega_low], function(i)
        c(reasons[[i]], sprintf("aragonite_undersaturated (%.2f < %.2f)",
                                ar[i], excl$aragonite_saturation$min)))
    } else {
      cli::cli_warn("No aragonite-saturation column found; skipping omega-aragonite exclusion.")
    }
  }

  # ---- 9. Organic pollution (TBT, hydrocarbons, sewage) ---------------------
  # Accepts numeric concentration (compared to $max) OR logical presence flag.
  if (!is.null(excl$pollution_organic)) {
    pol_col <- .find_col(c("pollution_organic", "pollution", "tbt",
                           "hydrocarbon", "organic_pollution"))
    if (!is.null(pol_col)) {
      p <- df[[pol_col]]
      pol_high <- if (is.numeric(p)) {
        !is.na(p) & p > (excl$pollution_organic$max %||% Inf)
      } else {
        suppressWarnings(!is.na(p) & as.logical(p))
      }
      excluded <- excluded | pol_high
      reasons[pol_high] <- lapply(seq_len(n)[pol_high], function(i)
        c(reasons[[i]], "pollution_organic_above_tolerance"))
    } else {
      cli::cli_warn("No organic-pollution column found; skipping pollution exclusion.")
    }
  }

  # ---- 10. Wave exposure (structural failure / dislodgement threshold) ------
  if (!is.null(excl$wave_exposure)) {
    wave_col <- .find_col(c("wave_exposure", "wave_energy", "wave_height",
                            "fetch"))
    if (!is.null(wave_col)) {
      w <- df[[wave_col]]
      wave_high <- .gt(w, excl$wave_exposure$max)
      excluded <- excluded | wave_high
      reasons[wave_high] <- lapply(seq_len(n)[wave_high], function(i)
        c(reasons[[i]], sprintf("wave_exposure_too_high (%.2f > %.2f)",
                                w[i], excl$wave_exposure$max)))
    } else if (.defined(excl$wave_exposure$max)) {
      cli::cli_warn("No wave-exposure column found; skipping wave exposure exclusion.")
    }
    # Minimum significant wave height (m) for exposure-obligate species
    if (.defined(excl$wave_exposure$min_hs_m)) {
      hs_col <- .find_col_pref(c("hs", "hs_m", "significant_wave_height",
                                 "wave_height"))
      if (!is.null(hs_col)) {
        hs <- df[[hs_col]]
        too_calm <- .lt(hs, excl$wave_exposure$min_hs_m)
        excluded <- excluded | too_calm
        reasons[too_calm] <- lapply(seq_len(n)[too_calm], function(i)
          c(reasons[[i]], sprintf("wave_exposure_too_sheltered (Hs %.2f < %.2f m)",
                                  hs[i], excl$wave_exposure$min_hs_m)))
      } else {
        cli::cli_warn("No wave-height column found; skipping minimum wave exposure exclusion.")
      }
    }
  }

  # ---- 11. Any other exclusion key -------------------------------------------
  # Species packages define limits beyond the ten above (pH, calcium,
  # ammonia, depth, host fish, excluded sediments, ...). Before 0.1.1 these
  # were silently ignored. Each is applied against a column of the same name
  # (or a listed alias) using whichever fields it defines:
  #   min / max          numeric limits
  #   required = TRUE    a logical or 0/1 column must be TRUE
  #   excluded = c(...)  categories that exclude the site
  #   active = TRUE      excludes every site (e.g. a harvest closure in force)
  handled <- c("temperature", "temperature_winter", "temperature_summer",
               "salinity", "dissolved_oxygen", "aragonite_saturation",
               "par_compensation", "air_temperature_min", "tidal_inundation",
               "wave_exposure", "pollution_organic")
  if (wt_is_general) handled <- c(handled, "water_temperature")
  aliases <- list(
    water_temperature = c("water_temperature", "temperature", "temp",
                          "temp_c", "water_temp"),
    calcium           = c("calcium", "ca_mgl"),
    ammonia           = c("ammonia", "nh3_n", "total_ammonia"),
    depth             = c("depth", "depth_m", "water_depth"),
    par_at_depth      = c("par_at_depth", "par", "par_d"),
    sediment_type     = c("sediment_type", "sediment", "substrate_type",
                          "substrate")
  )
  skipped <- character(0)
  .flag <- function(hit, label) {
    excluded <<- excluded | hit
    reasons[hit] <<- lapply(seq_len(n)[hit], function(i)
      c(reasons[[i]], label[i]))
  }
  for (key in setdiff(names(excl), handled)) {
    spec <- excl[[key]]
    if (!is.list(spec)) next
    if (isTRUE(spec$active)) {
      .flag(rep(TRUE, n), rep(paste0(key, "_active"), n))
      next
    }
    has_rule <- .defined(spec$min, spec$max) || isTRUE(spec$required) ||
      length(spec$excluded) > 0
    if (!has_rule) next
    col <- .find_col_pref(aliases[[key]] %||% key)
    if (is.null(col)) { skipped <- c(skipped, key); next }
    v <- df[[col]]
    if (is.numeric(v) && .defined(spec$min, spec$max)) {
      lo <- .lt(v, spec$min); hi <- .gt(v, spec$max)
      .flag(lo, sprintf("%s_too_low (%.3g < %.3g)", key, v, .lim(spec$min)))
      .flag(hi, sprintf("%s_too_high (%.3g > %.3g)", key, v, .lim(spec$max)))
    }
    if (isTRUE(spec$required)) {
      ok <- suppressWarnings(as.logical(if (is.numeric(v)) v != 0 else v))
      .flag(ok %in% FALSE, rep(paste0(key, "_absent"), n))
    }
    if (length(spec$excluded) > 0) {
      bad <- !is.na(v) & tolower(as.character(v)) %in% tolower(spec$excluded)
      .flag(bad, sprintf("%s_excluded (%s)", key, as.character(v)))
    }
  }
  if (length(skipped) > 0) {
    cli::cli_warn("No column found for exclusion{?s} {.val {skipped}}; skipped.")
  }

  # ---- Compile results -------------------------------------------------------
  df$excluded <- excluded
  df$exclusion_reason <- vapply(reasons, function(r) {
    if (length(r) == 0) NA_character_ else paste(r, collapse = "; ")
  }, character(1))

  n_excl <- sum(excluded)
  if (n_excl > 0) {
    cli::cli_inform(c(
      "i" = "{n_excl} location{?s} excluded by hard-stop criteria.",
      " " = "Run {.code dplyr::filter(result, excluded)} to inspect them."
    ))
  }

  df
}
