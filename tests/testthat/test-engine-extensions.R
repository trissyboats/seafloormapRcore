# Tests for engine extensions added 2026-05-11 to support the new species
# tolerance fields introduced by the 12 sibling packages.
#
# Covers:
#   - .score_numeric() inundation_envelope and par_envelope dispatch
#   - .score_row() generic binary_penalty dispatch
#   - .score_row() auxiliary-column computation (elev+tide -> inundation,
#     par_surface + Kd + depth -> par)
#   - check_exclusions() seven new handlers
#   - score_locations() unknown-type warning

# Helper: minimal tolerance spec ---------------------------------------------
make_tol <- function(scored = list(), exclusions = list(),
                     seasonal_overrides = list()) {
  list(scored = scored,
       exclusions = exclusions,
       seasonal_overrides = seasonal_overrides)
}

# ============================================================================
# .score_numeric: new envelope types
# ============================================================================

test_that("inundation_envelope scores inverted-U over inundation fraction", {
  p <- list(type = "inundation_envelope",
            optimal_min    = 0.3, optimal_max    = 0.6,
            acceptable_min = 0.1, acceptable_max = 0.9)
  f <- seafloormapRcore:::.score_numeric
  expect_equal(f(0.45, p), 1.0)        # inside optimal plateau
  expect_equal(f(0.05, p), 0)          # below acceptable
  expect_equal(f(0.95, p), 0)          # above acceptable
  expect_gt(f(0.2,  p), 0); expect_lt(f(0.2, p), 1)   # ramp up
  expect_gt(f(0.75, p), 0); expect_lt(f(0.75, p), 1)  # ramp down
})

test_that("par_envelope scores compensation -> plateau -> saturation floor", {
  p <- list(type = "par_envelope",
            compensation_min = 1, optimal_min = 5,
            optimal_max = 30, saturation_max = 45)
  f <- seafloormapRcore:::.score_numeric
  expect_equal(f(0.5, p), 0)           # below compensation
  expect_equal(f(20,  p), 1)           # in optimal plateau
  expect_gt(f(3,  p), 0); expect_lt(f(3,  p), 1)   # ramp from compensation
  expect_gt(f(40, p), 0.6); expect_lt(f(40, p), 1) # saturation taper
  expect_equal(f(60, p), 0.6)          # above saturation_max -> floor
})

# ============================================================================
# .score_row: envelope dispatchers with auxiliary-column fallback
# ============================================================================

test_that("inundation_envelope falls back to elevation + tidal_range", {
  tol <- make_tol(scored = list(
    inundation_pct = list(rank = 1, type = "inundation_envelope",
                          optimal_min = 0.4, optimal_max = 0.6,
                          acceptable_min = 0.0, acceptable_max = 1.0)
  ))
  # No direct inundation_pct column; provide elevation + tidal_range.
  # elev = 0 (MSL) with trng = 2 -> amp = 1 -> 1 - acos(0)/pi = 0.5
  row <- list(elevation_msl_m = 0, tidal_range = 2)
  out <- seafloormapRcore:::.score_row(row, tol)
  expect_true("inundation_pct" %in% names(out$variable_scores))
  expect_equal(out$variable_scores[["inundation_pct"]], 1)
})

test_that("inundation_envelope returns 1.0 fully submerged elev <= -amp", {
  tol <- make_tol(scored = list(
    inundation_pct = list(rank = 1, type = "inundation_envelope",
                          optimal_min = 0.9, optimal_max = 1.0,
                          acceptable_min = 0.5, acceptable_max = 1.0)
  ))
  row <- list(elevation_msl_m = -5, tidal_range = 2)  # always submerged
  out <- seafloormapRcore:::.score_row(row, tol)
  expect_equal(out$variable_scores[["inundation_pct"]], 1)
})

test_that("par_envelope falls back to par_surface + secchi + depth", {
  tol <- make_tol(scored = list(
    par = list(rank = 1, type = "par_envelope",
               compensation_min = 1, optimal_min = 5,
               optimal_max = 30, saturation_max = 45)
  ))
  # Kd = 1.7 / 5 = 0.34; PAR(2) = 40 * exp(-0.34 * 2) = 20.27 -> plateau
  row <- list(par_surface = 40, secchi_depth = 5, depth = 2)
  out <- seafloormapRcore:::.score_row(row, tol)
  expect_equal(out$variable_scores[["par"]], 1)
})

test_that("par_envelope falls back to chl-a when no Secchi", {
  tol <- make_tol(scored = list(
    par = list(rank = 1, type = "par_envelope",
               compensation_min = 1, optimal_min = 5,
               optimal_max = 30, saturation_max = 45)
  ))
  # No Secchi, only chl-a -> Kd via Lee 2005 fallback
  row <- list(par_surface = 40, chlorophyll_a = 2, depth = 5)
  out <- seafloormapRcore:::.score_row(row, tol)
  # PAR at 5 m with chl-a Kd should still produce a finite score in [0, 1]
  expect_true(!is.na(out$variable_scores[["par"]]))
  expect_gte(out$variable_scores[["par"]], 0)
  expect_lte(out$variable_scores[["par"]], 1)
})

test_that("par_envelope skips silently with no auxiliary inputs", {
  tol <- make_tol(scored = list(
    par = list(rank = 1, type = "par_envelope",
               compensation_min = 1, optimal_min = 5,
               optimal_max = 30, saturation_max = 45)
  ))
  row <- list(temperature = 15)  # nothing relevant
  out <- seafloormapRcore:::.score_row(row, tol)
  expect_true(is.na(out$score))
})

# ============================================================================
# .score_row: generic binary_penalty
# ============================================================================

test_that("generic binary_penalty applies penalty when flag is TRUE", {
  tol <- make_tol(scored = list(
    caulerpa_invasion = list(rank = 2, type = "binary_penalty",
                             penalty = 0.7)
  ))
  out_true  <- seafloormapRcore:::.score_row(list(caulerpa_invasion = TRUE),  tol)
  out_false <- seafloormapRcore:::.score_row(list(caulerpa_invasion = FALSE), tol)
  expect_equal(out_true$variable_scores[["caulerpa_invasion"]], 0.3)
  expect_equal(out_false$variable_scores[["caulerpa_invasion"]], 1)
})

test_that("binary_penalty accepts numeric 0/1 via as.logical coercion", {
  tol <- make_tol(scored = list(
    ice_scour = list(rank = 3, type = "binary_penalty", penalty = 0.5)
  ))
  expect_equal(
    seafloormapRcore:::.score_row(list(ice_scour = 1), tol)$variable_scores[["ice_scour"]],
    0.5
  )
  expect_equal(
    seafloormapRcore:::.score_row(list(ice_scour = 0), tol)$variable_scores[["ice_scour"]],
    1
  )
})

# ============================================================================
# score_locations: unknown-type warning
# ============================================================================

test_that("score_locations warns once about unknown scoring types", {
  tol <- make_tol(scored = list(
    weird_variable = list(rank = 1, type = "nonsense_curve",
                          optimal_min = 0, optimal_max = 1)
  ))
  df <- data.frame(weird_variable = 0.5, excluded = FALSE)
  expect_warning(score_locations(df, tol, verbose = FALSE),
                 "nonsense_curve")
})

# ============================================================================
# check_exclusions: new handlers
# ============================================================================

test_that("air_temperature_min excludes freeze locations", {
  tol <- make_tol(exclusions = list(air_temperature_min = list(min = -5)))
  df  <- data.frame(air_temperature_min = c(-10, -2, 5))
  out <- check_exclusions(df, tol)
  expect_equal(out$excluded, c(TRUE, FALSE, FALSE))
  expect_match(out$exclusion_reason[1], "air_temp_freeze")
})

test_that("tidal_inundation excludes too-dry and too-wet locations", {
  tol <- make_tol(exclusions = list(
    tidal_inundation = list(min = 0.2, max = 0.8)
  ))
  df  <- data.frame(inundation_pct = c(0.1, 0.5, 0.9))
  out <- check_exclusions(df, tol)
  expect_equal(out$excluded, c(TRUE, FALSE, TRUE))
  expect_match(out$exclusion_reason[1], "too_emergent")
  expect_match(out$exclusion_reason[3], "too_submerged")
})

test_that("tidal_inundation computes from elevation + tidal range when missing", {
  tol <- make_tol(exclusions = list(
    tidal_inundation = list(min = 0.2, max = 0.8)
  ))
  # elev=0, trng=2 -> inund=0.5 (in range, NOT excluded)
  # elev=0.95, trng=2 -> inund near 0 (excluded as too_emergent)
  df  <- data.frame(elevation_msl_m = c(0, 0.95),
                    tidal_range = c(2, 2))
  out <- check_exclusions(df, tol)
  expect_equal(out$excluded, c(FALSE, TRUE))
})

test_that("par_compensation excludes locations below compensation point", {
  tol <- make_tol(exclusions = list(
    par_compensation = list(min = 2)
  ))
  df <- data.frame(par = c(0.5, 5))
  out <- check_exclusions(df, tol)
  expect_equal(out$excluded, c(TRUE, FALSE))
  expect_match(out$exclusion_reason[1], "par_below_compensation")
})

test_that("par_compensation computes PAR from auxiliary columns", {
  tol <- make_tol(exclusions = list(
    par_compensation = list(min = 2)
  ))
  # Kd = 1.7/5 = 0.34 ; PAR(20) = 40 * exp(-6.8) ~= 0.044 -> excluded
  # Kd = 1.7/5 = 0.34 ; PAR(1)  = 40 * exp(-0.34) ~= 28.5 -> not excluded
  df <- data.frame(par_surface = c(40, 40),
                   secchi_depth = c(5, 5),
                   depth = c(20, 1))
  out <- check_exclusions(df, tol)
  expect_equal(out$excluded, c(TRUE, FALSE))
})

test_that("aragonite_saturation excludes undersaturated locations", {
  tol <- make_tol(exclusions = list(
    aragonite_saturation = list(min = 1.0)
  ))
  df  <- data.frame(aragonite_saturation = c(0.7, 1.5))
  out <- check_exclusions(df, tol)
  expect_equal(out$excluded, c(TRUE, FALSE))
  expect_match(out$exclusion_reason[1], "aragonite_undersaturated")
})

test_that("pollution_organic handles numeric concentration", {
  tol <- make_tol(exclusions = list(
    pollution_organic = list(max = 10)
  ))
  df  <- data.frame(pollution_organic = c(5, 25))
  out <- check_exclusions(df, tol)
  expect_equal(out$excluded, c(FALSE, TRUE))
})

test_that("pollution_organic handles logical flag", {
  tol <- make_tol(exclusions = list(pollution_organic = list()))
  df  <- data.frame(pollution_organic = c(FALSE, TRUE))
  out <- check_exclusions(df, tol)
  expect_equal(out$excluded, c(FALSE, TRUE))
})

test_that("wave_exposure excludes high-energy locations", {
  tol <- make_tol(exclusions = list(
    wave_exposure = list(max = 3.5)
  ))
  df  <- data.frame(wave_exposure = c(1.0, 5.0))
  out <- check_exclusions(df, tol)
  expect_equal(out$excluded, c(FALSE, TRUE))
  expect_match(out$exclusion_reason[2], "wave_exposure_too_high")
})

test_that("undefined exclusion criteria do not fire", {
  # No exclusions defined -> nothing excluded even with extreme data.
  tol <- make_tol(exclusions = list())
  df  <- data.frame(air_temperature_min = -50,
                    aragonite_saturation = 0.1,
                    wave_exposure = 999)
  suppressWarnings(out <- check_exclusions(df, tol))
  expect_equal(out$excluded, FALSE)
})

test_that("multiple exclusion reasons concatenate with semicolons", {
  tol <- make_tol(exclusions = list(
    air_temperature_min  = list(min = -5),
    aragonite_saturation = list(min = 1.0)
  ))
  df <- data.frame(air_temperature_min = -20,
                   aragonite_saturation = 0.5)
  out <- check_exclusions(df, tol)
  expect_true(out$excluded[1])
  expect_match(out$exclusion_reason[1], "air_temp_freeze")
  expect_match(out$exclusion_reason[1], "aragonite_undersaturated")
})
