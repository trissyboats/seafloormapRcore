# Exclusion keys beyond the ten built-in ones (added in 0.1.1). Before 0.1.1
# these were ignored, so a freshwater pearl mussel site at 27 C scored High.

tol_fw <- list(exclusions = list(
  water_temperature = list(min = 0, max = 25),
  ph                = list(min = 6.2, max = 8.2),
  ammonia           = list(max = 0.04),
  host_fish_present = list(required = TRUE),
  sediment_type     = list(excluded = c("mud", "bedrock"))
))

test_that("water_temperature works as the general temperature limit", {
  df <- data.frame(water_temperature = c(15, 27, -1))
  out <- check_exclusions(df, list(exclusions = tol_fw$exclusions[1]))
  expect_equal(out$excluded, c(FALSE, TRUE, TRUE))
  expect_match(out$exclusion_reason[2], "temp_too_hot")
})

test_that("numeric, required and category exclusions apply", {
  df <- data.frame(water_temperature = 15,
                   ph = c(7, 5.9, 7, 7, 7, NA),
                   ammonia = c(0.01, 0.01, 0.05, 0.01, 0.01, 0.01),
                   host_fish_present = c(TRUE, TRUE, TRUE, FALSE, TRUE, NA),
                   sediment_type = c("gravel", "gravel", "gravel", "gravel",
                                     "Mud", "gravel"))
  out <- check_exclusions(df, tol_fw)
  expect_equal(out$excluded, c(FALSE, TRUE, TRUE, TRUE, TRUE, FALSE))
  expect_match(out$exclusion_reason[2], "ph_too_low")
  expect_match(out$exclusion_reason[3], "ammonia_too_high")
  expect_match(out$exclusion_reason[4], "host_fish_present_absent")
  expect_match(out$exclusion_reason[5], "sediment_type_excluded")
})

test_that("0/1 columns work for required keys", {
  df <- data.frame(host_fish_present = c(1, 0))
  out <- check_exclusions(df, list(exclusions = tol_fw$exclusions["host_fish_present"]))
  expect_equal(out$excluded, c(FALSE, TRUE))
})

test_that("missing columns are skipped with one warning", {
  df <- data.frame(water_temperature = 15)
  expect_warning(out <- check_exclusions(df, tol_fw), "No column found")
  expect_false(out$excluded)
})

test_that("an active closure excludes every site; an inactive one none", {
  df <- data.frame(x = 1:2)
  on  <- list(exclusions = list(hab_closure = list(active = TRUE)))
  off <- list(exclusions = list(hab_closure = list(active = FALSE)))
  expect_true(all(check_exclusions(df, on)$excluded))
  expect_false(any(check_exclusions(df, off)$excluded))
})

test_that("depth uses positive = subtidal", {
  df <- data.frame(depth = c(-5, 10, 120))
  tol <- list(exclusions = list(depth = list(min = -3, max = 110)))
  expect_equal(check_exclusions(df, tol)$excluded, c(TRUE, FALSE, TRUE))
})

test_that("the example data give the same result as before", {
  res <- suppressMessages(check_exclusions(example_survey, example_tolerances))
  expect_equal(sum(res$excluded), 2)
})

test_that("the exact column name wins over an alias earlier in the data", {
  df <- data.frame(par = 500, par_at_depth = 5)
  tol <- list(exclusions = list(par_at_depth = list(min = 10)))
  expect_true(check_exclusions(df, tol)$excluded)
  # A `temperature` column is still used ahead of `water_temperature`
  df2 <- data.frame(water_temperature = 15, temperature = 35)
  tol2 <- list(exclusions = list(temperature = list(max = 30)))
  expect_true(check_exclusions(df2, tol2)$excluded)
})

test_that("unit-suffixed fields are read as plain limits", {
  df <- data.frame(inundation_pct = c(0.5, 0.1, 0.99),
                   par = c(10, 0.5, 10),
                   aragonite_saturation = c(2, 2, 0.8),
                   hs = c(1.5, 1.5, 0.3))
  tol <- list(exclusions = list(
    tidal_inundation     = list(min_pct = 0.2, max_pct = 0.95),
    par_compensation     = list(min_mol_m2_d = 2),
    aragonite_saturation = list(min_omega_arag = 1),
    wave_exposure        = list(min_hs_m = 0.8)))
  out <- check_exclusions(df, tol)
  expect_equal(out$excluded, c(FALSE, TRUE, TRUE))
  expect_match(out$exclusion_reason[2], "too_emergent")
  expect_match(out$exclusion_reason[2], "par_below_compensation")
  expect_match(out$exclusion_reason[3], "too_submerged")
  expect_match(out$exclusion_reason[3], "aragonite")
  expect_match(out$exclusion_reason[3], "wave_exposure_too_sheltered")
})
