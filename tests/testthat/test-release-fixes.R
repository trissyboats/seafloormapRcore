# Regression tests for bugs found while writing runnable examples (Dec 2026).

res_example <- function() {
  suppressMessages(predict_suitability(example_survey, example_tolerances,
                                       contours = FALSE))
}

test_that("example data load and score", {
  expect_equal(nrow(example_survey), 64)
  res <- res_example()
  expect_true(all(c("suitability", "suitability_class") %in% names(res)))
  expect_true(length(unique(res$suitability_class)) > 1)
})

test_that("assess_gear_feasibility treats positive depth as subtidal", {
  df <- data.frame(lat = 56.4, lon = -5.5,
                   depth = c(10, -1),                # subtidal, intertidal
                   current_velocity = 0.2,
                   substrate_hardness_class = "hard")
  out <- assess_gear_feasibility(df, verbose = FALSE)
  # Longline needs 4-25 m: the 10 m point fits, the -1 m point does not
  expect_equal(out$gear_longline_feasible, c(TRUE, FALSE))
  # Intertidal rack needs -2 to 2 m: the reverse
  expect_equal(out$gear_intertidal_rack_feasible, c(FALSE, TRUE))
})

test_that("assess_gear_feasibility reports progress without error", {
  expect_no_error(suppressMessages(assess_gear_feasibility(res_example())))
})

test_that("identify_resilient_sites reports progress without error", {
  res  <- res_example()
  proj <- project_suitability(res, example_tolerances, verbose = FALSE)
  expect_no_error(suppressMessages(identify_resilient_sites(proj, res)))
})

test_that("score_settlement works on a raw survey", {
  out <- score_settlement(example_survey, "ostrea_edulis", verbose = FALSE)
  expect_true(all(c("settlement_suitability", "settlement_class",
                    "settlement_excluded") %in% names(out)))
})

test_that("score_settlement keeps an existing excluded column", {
  res <- res_example()
  res$excluded <- TRUE
  out <- score_settlement(res, "ostrea_edulis", verbose = FALSE)
  expect_true(all(out$settlement_excluded))
})

test_that("tolerance lists are accepted where a species key was required", {
  on.exit(reset_tolerance_update("all", verbose = FALSE))
  res <- res_example()
  pd  <- sensitivity_analysis(res, example_tolerances, "temperature",
                              verbose = FALSE)
  expect_true(nrow(pd) > 0)

  set.seed(1)
  rec <- example_survey[, c("lat", "lon", "temperature", "salinity")]
  rec$presence <- rbinom(nrow(rec), 1, plogis(2 - abs(rec$temperature - 15)))
  # Two example points are excluded (suitability 0), so the likelihood can
  # reach log(0) and the fitter falls back from L-BFGS-B to Nelder-Mead with
  # a warning. That fallback is intended behaviour; this test is about the
  # tolerance-list argument.
  fit <- suppressWarnings(suppressMessages(update_species_tolerances(
    rec, example_tolerances, update_vars = "temperature", verbose = FALSE)))
  expect_false(is.null(get_tolerance_posteriors("exemplum_exemplum")))
})

test_that("sensitivity_analysis keeps categorical variables in the background", {
  res <- res_example()
  expect_no_warning(
    pd <- sensitivity_analysis(res, example_tolerances, "temperature",
                               verbose = FALSE))
  # The old code gave NA (scored as "unknown", 0.5) for substrate; now it
  # holds the most common class, so the curve differs from one without it
  res_nosub <- res; res_nosub$substrate <- NULL
  pd2 <- sensitivity_analysis(res_nosub, example_tolerances, "temperature",
                              verbose = FALSE)
  expect_false(isTRUE(all.equal(pd$suitability, pd2$suitability)))
})
