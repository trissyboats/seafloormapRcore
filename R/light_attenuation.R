# =============================================================================
# Light attenuation, PAR-at-depth, and tidal inundation
#
# Photosynthetically Active Radiation (PAR, 400-700 nm) reaching the seafloor
# is the limiting factor for benthic photosynthesisers — seagrasses, kelps,
# coralline algae, mangroves at low water, salt-marsh angiosperms. This module
# provides:
#
#   - compute_kd_from_secchi()   Poole-Atkins approximation
#   - compute_kd_from_chla()     Lee et al. (2005) empirical model (simplified)
#   - compute_par_at_depth()     Beer-Lambert
#   - score_par()                rank-weighted scoring of PAR availability vs species
#                                tolerance (uses tolerances$scored$par)
#   - score_tidal_inundation()   for emergent / amphibious vegetation
#
# References:
#   Poole H.H. & Atkins W.R.G. (1929) Photo-electric measurements of submarine
#     illumination throughout the year. J Mar Biol Assoc UK 16: 297-324.
#   Lee Z., Du K. & Arnone R. (2005) A model for the diffuse attenuation
#     coefficient of downwelling irradiance. J Geophys Res 110: C02016.
#   Duarte C.M. (1991) Seagrass depth limits. Aquatic Botany 40: 363-377.
#   Dennison W.C. et al. (1993) Assessing water quality with submersed aquatic
#     vegetation. BioScience 43: 86-94.
# =============================================================================


#' Compute diffuse attenuation coefficient Kd from Secchi depth
#'
#' @description
#' Poole-Atkins (1929) approximation: `Kd ~ 1.7 / Z_secchi`. This is the
#' standard rule-of-thumb relationship between Secchi disc depth and the
#' diffuse attenuation coefficient for photosynthetically active radiation.
#'
#' @param secchi_m Numeric vector. Secchi disc depth in metres.
#' @return Numeric vector. Diffuse attenuation coefficient `Kd` in m^-1.
#' @export
#' @examples
#' compute_kd_from_secchi(c(2, 5, 10))
compute_kd_from_secchi <- function(secchi_m) {
  if (any(secchi_m <= 0, na.rm = TRUE)) {
    cli::cli_warn("Non-positive Secchi values coerced to NA.")
    secchi_m[secchi_m <= 0] <- NA_real_
  }
  1.7 / secchi_m
}


#' Compute diffuse attenuation coefficient Kd from chlorophyll-a
#'
#' @description
#' Simplified empirical fit consistent with Lee et al. (2005) for case-1 to
#' moderately case-2 coastal waters. `Kd(PAR) ~ 0.04 + 0.066 * chl^0.62 + cdom_m`
#' where `cdom_m` is an optional CDOM contribution (default 0).
#'
#' @param chla_ug_l Numeric vector. Chlorophyll-a in ug/L.
#' @param cdom_m Numeric. CDOM-driven attenuation in m^-1 (default 0).
#' @return Numeric vector. Approximate `Kd(PAR)` in m^-1.
#' @export
#' @examples
#' compute_kd_from_chla(c(0.5, 2, 10))
compute_kd_from_chla <- function(chla_ug_l, cdom_m = 0) {
  chla_ug_l <- pmax(chla_ug_l, 0)
  0.04 + 0.066 * chla_ug_l^0.62 + cdom_m
}


#' Compute PAR at depth from surface PAR and Kd
#'
#' @description
#' Beer-Lambert decay: `PAR(z) = PAR(0) * exp(-Kd * z)`. Depths >0 mean below
#' surface; emerged points (negative depth in our seafloormapR convention)
#' return surface-PAR unchanged.
#'
#' @param par_surface Numeric. Surface PAR (mol photons m^-2 d^-1, or any
#'   consistent unit).
#' @param depth_m Numeric vector. Depth below surface in metres (positive).
#' @param kd Numeric vector. Diffuse attenuation coefficient `Kd` in m^-1.
#' @return Numeric vector. PAR at depth, same units as `par_surface`.
#' @examples
#' compute_par_at_depth(par_surface = 40, depth_m = c(1, 5, 10), kd = 0.2)
#' @export
compute_par_at_depth <- function(par_surface, depth_m, kd) {
  z <- pmax(depth_m, 0)
  par_surface * exp(-kd * z)
}


#' Score PAR availability against species tolerance
#'
#' @description
#' Used by photosynthetic-species packages (seagrassmapR, mangrovemapR,
#' macroalgaemapR, etc.). Reads PAR-at-depth from the dataframe (or computes
#' it from Secchi/chl-a + depth if absent) and compares against
#' `tolerances$scored$par` which defines `compensation_min`,
#' `optimal_min`, `optimal_max` (PAR units must match across data and
#' tolerances).
#'
#' Compensation point is the minimum PAR sustaining net photosynthesis
#' (Duarte 1991: ~10-15% of surface PAR for most seagrasses).
#'
#' @param df Survey dataframe. Should contain `par` (PAR at depth) OR enough
#'   information to compute it: `par_surface` plus either `kd` or `secchi`
#'   or `chl_a`, plus `depth`.
#' @param tolerances Tolerance list with a `scored$par` entry.
#' @return Numeric vector \[0, 1\] of per-row PAR scores.
#' @examples
#' tol <- list(scored = list(par = list(rank = 1, compensation_min = 3,
#'                                     optimal_min = 10, optimal_max = 40,
#'                                     saturation_max = 60)))
#' survey <- data.frame(depth = c(1, 5, 15), par_surface = 40, kd = 0.25)
#' score_par(survey, tol)
#' @export
score_par <- function(df, tolerances) {
  par_def <- tolerances$scored$par
  if (is.null(par_def)) {
    cli::cli_abort("Species tolerance has no scored$par entry.")
  }

  # Resolve PAR per row
  if ("par" %in% tolower(names(df))) {
    par_at_depth <- df[[which(tolower(names(df)) == "par")[1]]]
  } else {
    par_surf <- if ("par_surface" %in% tolower(names(df)))
      df[[which(tolower(names(df)) == "par_surface")[1]]]
    else 30  # plausible global mean mol m^-2 d^-1; documented in defaults

    # Resolve Kd
    if ("kd" %in% tolower(names(df))) {
      kd <- df[[which(tolower(names(df)) == "kd")[1]]]
    } else if ("secchi" %in% tolower(names(df))) {
      kd <- compute_kd_from_secchi(df[[which(tolower(names(df)) == "secchi")[1]]])
    } else if (any(c("chl_a", "chlorophyll_a", "chla") %in% tolower(names(df)))) {
      ix <- which(tolower(names(df)) %in% c("chl_a", "chlorophyll_a", "chla"))[1]
      kd <- compute_kd_from_chla(df[[ix]])
    } else {
      cli::cli_warn("No PAR/Kd/Secchi/chl-a column; PAR scoring skipped.")
      return(rep(NA_real_, nrow(df)))
    }

    depth <- if ("depth" %in% tolower(names(df)))
      df[[which(tolower(names(df)) == "depth")[1]]]
    else 0

    par_at_depth <- compute_par_at_depth(par_surf, depth, kd)
  }

  # Score against the species envelope
  c_min <- par_def$compensation_min %||% 0
  o_min <- par_def$optimal_min       %||% c_min
  o_max <- par_def$optimal_max       %||% Inf
  saturation_max <- par_def$saturation_max %||% (o_max * 1.5)

  out <- rep(NA_real_, length(par_at_depth))
  ok  <- !is.na(par_at_depth)
  x   <- par_at_depth[ok]

  s <- ifelse(x < c_min,
              0,
       ifelse(x < o_min,
              (x - c_min) / pmax(o_min - c_min, .Machine$double.eps),
       ifelse(x <= o_max,
              1.0,
       ifelse(x <= saturation_max,
              1 - 0.4 * (x - o_max) / pmax(saturation_max - o_max, .Machine$double.eps),
              0.6))))
  out[ok] <- pmax(0, pmin(1, s))
  out
}


#' Score tidal inundation against species tolerance
#'
#' @description
#' For amphibious vegetation (mangroves, salt-marsh angiosperms).
#' Reads `inundation_pct` (0-1, fraction of time inundated by tide) or
#' computes it from `elevation_msl_m` plus tidal range, and scores against
#' `tolerances$scored$tidal_inundation` which defines `optimal_min`,
#' `optimal_max`, `acceptable_min`, `acceptable_max`.
#'
#' @param df Survey dataframe.
#' @param tolerances Tolerance list with a `scored$tidal_inundation` entry.
#' @param tidal_range_m Numeric. Local tidal range (default 1.5 m).
#' @return Numeric vector \[0, 1\] of inundation scores.
#' @examples
#' tol <- list(scored = list(tidal_inundation = list(
#'   optimal_min = 0.3, optimal_max = 0.6,
#'   acceptable_min = 0.1, acceptable_max = 0.9)))
#' marsh <- data.frame(elevation_msl_m = c(-1, 0, 0.6, 1.2))
#' score_tidal_inundation(marsh, tol, tidal_range_m = 2)
#' @export
score_tidal_inundation <- function(df, tolerances, tidal_range_m = 1.5) {
  td <- tolerances$scored$tidal_inundation
  if (is.null(td)) {
    cli::cli_abort("Species tolerance has no scored$tidal_inundation entry.")
  }

  if ("inundation_pct" %in% tolower(names(df))) {
    pct <- df[[which(tolower(names(df)) == "inundation_pct")[1]]]
  } else if ("elevation_msl_m" %in% tolower(names(df))) {
    el  <- df[[which(tolower(names(df)) == "elevation_msl_m")[1]]]
    # Linear approximation: at elevation = +tidal_range/2 (MHW) inundation = 0;
    # at elevation = -tidal_range/2 (MLW) inundation = 1.
    pct <- pmax(0, pmin(1, 0.5 - el / tidal_range_m))
  } else {
    cli::cli_warn("No inundation_pct or elevation_msl_m column; inundation scoring skipped.")
    return(rep(NA_real_, nrow(df)))
  }

  o_min <- td$optimal_min    %||% 0
  o_max <- td$optimal_max    %||% 1
  a_min <- td$acceptable_min %||% 0
  a_max <- td$acceptable_max %||% 1

  out <- rep(NA_real_, length(pct))
  ok  <- !is.na(pct)
  x   <- pct[ok]

  s <- ifelse(x < a_min | x > a_max,
              0,
       ifelse(x < o_min,
              (x - a_min) / pmax(o_min - a_min, .Machine$double.eps),
       ifelse(x <= o_max,
              1.0,
              1 - (x - o_max) / pmax(a_max - o_max, .Machine$double.eps))))
  out[ok] <- pmax(0, pmin(1, s))
  out
}
