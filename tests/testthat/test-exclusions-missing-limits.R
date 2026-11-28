# A species need not define every exclusion limit. Comparing against a limit it
# does not define used to give logical(0), which collapsed the whole `excluded`
# vector and killed the run ("replacement has 0 rows, data has N"). Freshwater
# mussels define no temperature or salinity limits; seagrass defines no oxygen
# limit. An undefined limit now means no exclusion on that side.

.df <- function(n = 8) {
  data.frame(lat = 51, lon = -4,
             temperature      = c(2, 10, 15, 20, 30, 12, 14, 16)[seq_len(n)],
             salinity         = c(1, 5, 20, 30, 34, 40, 3, 33)[seq_len(n)],
             dissolved_oxygen = c(1, 2, 5, 8, 9, 3.5, 6, 7)[seq_len(n)])
}
.run <- function(df, excl) {
  suppressMessages(suppressWarnings(check_exclusions(df, list(exclusions = excl))))
}

test_that("freshwater-style: only an oxygen limit is defined", {
  df <- .df()
  expect_no_warning(out <- suppressMessages(check_exclusions(df, list(
    exclusions = list(dissolved_oxygen = list(min = 3)))))) 
  expect_length(out$excluded, nrow(df))
  expect_identical(out$excluded, df$dissolved_oxygen < 3)
})

test_that("seagrass-style: temperature and salinity limits but no oxygen limit", {
  df <- .df()
  out <- .run(df, list(
    temperature = list(min = 5, max = 25),
    salinity    = list(min_cold = 10, min_warm = 20, temp_pivot = 15, max = 38)))
  expect_length(out$excluded, nrow(df))
  expect_true(all(out$excluded[df$temperature < 5 | df$temperature > 25]))
  expect_false(any(out$excluded[df$dissolved_oxygen < 3 &
                                df$temperature >= 5 & df$temperature <= 25 &
                                df$salinity >= 20 & df$salinity <= 38]))
})

test_that("no exclusions at all excludes nothing", {
  out <- .run(.df(), list())
  expect_identical(out$excluded, rep(FALSE, 8))
})

test_that("one-sided salinity limits apply only on the side that is defined", {
  df <- .df()
  hi_only <- .run(df, list(salinity = list(max = 35)))
  expect_identical(hi_only$excluded, df$salinity > 35)
  cold_only <- .run(df, list(salinity = list(min_cold = 10)))     # no pivot, no warm minimum
  expect_identical(cold_only$excluded, df$salinity < 10)
  warm_only <- .run(df, list(salinity = list(min_warm = 10)))
  expect_identical(warm_only$excluded, df$salinity < 10)
})

test_that("a full specification behaves as it always did", {
  df <- .df()
  ex <- list(temperature = list(min = 5, max = 25),
             salinity = list(min_cold = 10, min_warm = 20, temp_pivot = 15, max = 38),
             dissolved_oxygen = list(min = 3))
  out <- .run(df, ex)
  sal_min <- ifelse(df$temperature > 15, 20, 10)
  expected <- df$temperature < 5 | df$temperature > 25 |
              df$salinity < sal_min | df$salinity > 38 |
              df$dissolved_oxygen < 3
  expect_identical(out$excluded, expected)
})

test_that("missing-column warnings appear only when the species has limits to apply", {
  df <- .df()[, c("lat", "lon", "temperature")]
  expect_warning(suppressMessages(check_exclusions(df, list(exclusions = list(
    salinity = list(max = 35))))), "salinity")
  expect_no_warning(suppressMessages(check_exclusions(df, list(exclusions = list(
    temperature = list(min = 5))))))
})

test_that("a missing season does not turn the result into NA", {
  df <- .df(); df$season <- c("winter", NA, "summer", NA, "winter", "summer", NA, "winter")
  out <- .run(df, list(temperature = list(min = 0, max = 40),
                       temperature_winter = list(min = 5), temperature_summer = list(max = 25)))
  expect_false(anyNA(out$excluded))
})
