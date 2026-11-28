# Suitability exports: GeoTIFF with its QGIS style, and contour GeoPackage.

test_that("export_geotiff and export_contours still write readable files", {
  skip_if_not_installed("terra")
  g <- expand.grid(lat = 56 + seq(0, 0.004, length.out = 15), lon = -5 + seq(0, 0.006, length.out = 15))
  g$suitability <- (g$lon + 5) / 0.006
  g$excluded <- FALSE
  f <- tempfile(fileext = ".tif")
  suppressMessages(export_geotiff(g, f))
  expect_true(file.exists(f) && file.exists(sub("tif$", "qml", f)))
  r <- terra::rast(f)
  expect_equal(terra::nlyr(r), 4L)
  v <- terra::values(r[[1]])
  expect_true(all(v[is.finite(v)] >= 0 & v[is.finite(v)] <= 1))
  gpkg <- suppressMessages(export_contours(f, interval = 0.25))
  lines <- terra::vect(gpkg)
  expect_gt(nrow(lines), 0L)
  expect_true(all(round(as.numeric(as.character(lines$level)), 2) %in% c(0.25, 0.5, 0.75)))
})
