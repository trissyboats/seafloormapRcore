# Lake water level and coastal tide reduction. Positive depth is below the
# reference; a HIGHER water surface at survey time must give a SMALLER reduced
# depth.

lake <- function() data.frame(
  depth = c(5, 5, 5, 5),
  date = c("2026-06-01 09:00:00", "2026-06-01 15:00:00",
           "2026-07-15 10:00:00", "2026-07-15 10:00:05"))

test_that("each survey date gets its own lake offset, with the right sign", {
  out <- apply_water_level(lake(), data.frame(date = c("2026-06-01", "2026-07-15"),
                                              offset_m = c(0.40, -0.25)))
  expect_equal(out$depth, c(4.6, 4.6, 5.25, 5.25))
  expect_equal(out$depth_raw_m, rep(5, 4))
  expect_equal(out$water_level_offset_m, c(0.4, 0.4, -0.25, -0.25))
  expect_equal(attr(out, "vertical")$method, "water_level")
})

test_that("the survey date is the local date in tz", {
  d <- data.frame(depth = 3, date = "2026-06-01T23:30:00Z")
  offs <- data.frame(date = "2026-06-02", offset_m = 0.5)
  expect_equal(apply_water_level(d, offs, tz = "Africa/Cairo")$depth, 2.5)
  expect_error(apply_water_level(d, offs), "2026-06-01")
})

test_that("a missing, repeated or unusable lake offset is an error, never a silent zero", {
  expect_error(apply_water_level(lake(), data.frame(date = "2026-06-01", offset_m = 0.4)),
               "2026-07-15")
  expect_error(apply_water_level(lake(), data.frame(
    date = c("2026-06-01", "2026-06-01", "2026-07-15"), offset_m = c(1, 2, 3))), "more than once")
  expect_error(apply_water_level(lake(), data.frame(
    date = c("2026-06-01", "2026-07-15"), offset_m = c(NA, 1))), "offset_m")
  bad <- lake(); bad$date[2] <- "junk"
  expect_error(apply_water_level(bad, data.frame(date = c("2026-06-01", "2026-07-15"),
                                                 offset_m = c(0, 0))), "date")
  # a single number is allowed, and then no dates are needed
  expect_equal(apply_water_level(data.frame(depth = c(2, 3)), 0.5)$depth, c(1.5, 2.5))
})

# -- Tide ----------------------------------------------------------------------

station <- list(name = "Test station", lat = 22, lon = 39, Z0 = 2,
                constituents = data.frame(name = c("M2", "K1"), amplitude = c(0.5, 0.2),
                                          phase = c(100, 200)))
when <- as.POSIXct("2026-06-01", tz = "UTC") + 3600 * 0:24
no_python <- file.path(tempdir(), "no-such-python")

test_that("harmonic tide heights are relative to mean sea level", {
  out <- tide_heights(when, 22, 39, method = "harmonic", port_override = station)
  above_datum <- suppressWarnings(auto_tidal_correct(
    data.frame(lat = 22, lon = 39, depth = 20, date = when),
    port_override = station, verbose = FALSE))$tidal_height_pred_m
  unrounded <- seafloormapRcore:::.predict_harmonic_heights(
    when, seafloormapRcore:::.validate_port_override(station))
  expect_equal(out$tide_msl_m, unrounded - station$Z0, tolerance = 1e-8)
  # auto_tidal_correct() reports millimetres
  expect_lte(max(abs(out$tide_msl_m - (above_datum - station$Z0))), 0.0005 + 1e-9)
  expect_lt(abs(mean(out$tide_msl_m)), 0.15)
  info <- attr(out, "vertical")
  expect_equal(info$method, "harmonic")
  expect_equal(info$station, "Test station")
})

test_that("reducing depths subtracts the tide, and a datum below mean sea level is added to it", {
  df <- data.frame(lat = 22, lon = 39, depth = 10, date = when)
  msl <- reduce_tide(df, method = "harmonic", port_override = station)
  expect_equal(msl$depth, 10 - msl$tide_msl_m)
  expect_equal(msl$depth_raw_m, rep(10, 25))
  datum <- reduce_tide(df, method = "harmonic", port_override = station,
                       msl_above_datum_m = 1.5)
  expect_equal(msl$depth - datum$depth, rep(1.5, 25))
  expect_equal(attr(datum, "vertical")$msl_above_datum_m, 1.5)
  shallow <- reduce_tide(transform(df, depth = 0.1), method = "harmonic", port_override = station)
  expect_true(any(shallow$depth < 0))              # drying ground is kept, not clamped away
})

test_that("with no way to predict the tide it stops rather than returning raw depths", {
  df <- data.frame(lat = 0, lon = -140, depth = 10, date = when)      # mid-Pacific
  expect_error(reduce_tide(df, method = "harmonic"), "gauge")
  expect_error(reduce_tide(df, method = "auto", python = no_python), "gauge")
  expect_error(reduce_tide(df, method = "pytmd", python = no_python), "pyTMD")
  df$date[3] <- NA
  expect_error(reduce_tide(transform(df, lat = 22, lon = 39), method = "harmonic",
                           port_override = station), "time")
})

test_that("auto uses the built-in gauges when pyTMD is not available, and says so", {
  expect_message(out <- tide_heights(when, 51.12, 1.32, python = no_python), "harmonic")
  expect_equal(attr(out, "vertical")$method, "harmonic")
  expect_match(attr(out, "vertical")$station, "Dover")
})

# A stand-in pyTMD package. This tests the R-to-Python plumbing only: whether
# the real pyTMD accepts this call is NOT tested here.
fake_pytmd <- function(body) {
  d <- tempfile("fakepy_"); dir.create(file.path(d, "pyTMD"), recursive = TRUE)
  writeLines("", file.path(d, "pyTMD", "__init__.py"))
  writeLines(c("import numpy as np",
               "def tide_elevations(x, y, t, **kw):", body),
             file.path(d, "pyTMD", "compute.py"))
  models <- tempfile("models_"); dir.create(file.path(models, "EOT20"), recursive = TRUE)
  list(path = d, models = models)
}
have_numpy <- function() {
  py <- Sys.which("python3")
  nzchar(py) && system2(py, c("-c", shQuote("import numpy")), stdout = FALSE, stderr = FALSE) == 0
}

test_that("pyTMD is used when present, with each point's own position and time", {
  skip_if_not(have_numpy())
  fake <- fake_pytmd(c("    assert kw['model'] == 'EOT20' and kw['type'] == 'drift'",
                       "    return np.asarray(x) / 1000.0 + np.arange(len(t)) * 0.01"))
  withr_env <- Sys.getenv("PYTHONPATH"); Sys.setenv(PYTHONPATH = fake$path)
  on.exit(Sys.setenv(PYTHONPATH = withr_env))
  out <- tide_heights(when[1:3], c(51, 51.1, 51.2), c(1, 2, 3), directory = fake$models)
  expect_equal(out$tide_msl_m, c(0.001, 0.012, 0.023), tolerance = 1e-9)
  expect_equal(attr(out, "vertical")$method, "pytmd")
  expect_equal(attr(out, "vertical")$model, "EOT20")
})

test_that("if pyTMD cannot cover the points, auto falls back with a warning and pytmd stops", {
  skip_if_not(have_numpy())
  fake <- fake_pytmd("    return np.full(len(t), np.nan)")
  old <- Sys.getenv("PYTHONPATH"); Sys.setenv(PYTHONPATH = fake$path)
  on.exit(Sys.setenv(PYTHONPATH = old))
  expect_warning(out <- tide_heights(when[1:3], 51.12, 1.32, directory = fake$models), "pyTMD")
  expect_equal(attr(out, "vertical")$method, "harmonic")
  expect_error(tide_heights(when[1:3], 51.12, 1.32, method = "pytmd", directory = fake$models),
               "pyTMD")
})
