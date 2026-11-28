# The QGIS style written next to a suitability GeoTIFF uses the open viridis ramp.

style <- function() {
  f <- tempfile(fileext = ".tif")
  paste(readLines(export_qml_style(f)), collapse = "\n")
}
attr_of <- function(xml, name) {
  items <- regmatches(xml, gregexpr("<item [^>]*/>", xml))[[1]]
  sub(sprintf('.* %s="([^"]*)".*', name), "\\1", items)
}

testthat::test_that("the ramp is viridis, evenly spaced from 0.05 to 1, with zero left transparent", {
  xml <- style()
  value <- as.numeric(attr_of(xml, "value"))
  colour <- attr_of(xml, "color")
  alpha <- as.integer(attr_of(xml, "alpha"))
  testthat::expect_identical(alpha[1], 0L)
  testthat::expect_equal(value, c(0, 0.05, 0.2875, 0.525, 0.7625, 1))
  testthat::expect_identical(colour[-1], c("#440154", "#3b528b", "#21908c", "#5dc863", "#fde725"))
  # viridis gets steadily lighter, so higher always reads as lighter
  light <- colSums(grDevices::col2rgb(colour[-1]) * c(0.2126, 0.7152, 0.0722))
  testthat::expect_true(all(diff(light) > 0))
})

testthat::test_that("nothing alters the ramp's colours when QGIS draws it", {
  xml <- style()
  testthat::expect_match(xml, 'brightness="0" contrast="0" gamma="1"', fixed = TRUE)
  testthat::expect_match(xml, 'colorizeOn="0" saturation="0"', fixed = TRUE)
})
