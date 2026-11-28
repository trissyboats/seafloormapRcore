test_that("predict_suitability rejects bad inputs cleanly", {
  expect_error(predict_suitability(data = 42, tolerances = list()),
               "must be a dataframe")
  expect_error(predict_suitability(
                 data = data.frame(lat = 0, lon = 0, date = "2024-01-01"),
                 tolerances = list()),
               "tolerance list")
})

test_that("internal coord standardiser handles common synonyms", {
  df  <- data.frame(latitude = 1, longitude = 2)
  out <- seafloormapRcore:::.standardise_coords(df)
  expect_true(all(c("lat", "lon") %in% names(out)))
})


# ---- threshold_decay: both spellings, and no crash on an unreadable spec -------------

test_that("threshold_decay reads optimal_max/hard_max and threshold/decay_to_zero_at alike", {
  a <- list(type = "threshold_decay", optimal_max = 5, hard_max = 25)
  b <- list(type = "threshold_decay", threshold = 5, decay_to_zero_at = 25)
  x <- c(0, 5, 10, 15, 25, 40)
  expect_equal(vapply(x, .score_numeric, numeric(1), params = a),
               vapply(x, .score_numeric, numeric(1), params = b))
  expect_equal(vapply(x, .score_numeric, numeric(1), params = b),
               c(1, 1, 0.75, 0.5, 0, 0))
})

test_that("a threshold_decay spec with no readable threshold is skipped, not fatal", {
  expect_true(is.na(.score_numeric(3, list(type = "threshold_decay"))))
  tl <- list(seasonal_overrides = list(), scored = list(
    good = list(rank = 1, type = "optimal_range", optimal_min = 10, optimal_max = 20,
                acceptable_min = 5, acceptable_max = 25),
    odd  = list(rank = 2, type = "threshold_decay")))
  sc <- .score_row(list(good = 15, odd = 3), tl)
  expect_false(is.na(sc$score))                       # scored on the readable variable
  expect_false("odd" %in% names(sc$variable_scores))
})


# ---- fishing_intensity without a trawl depth limit -----------------------------------------

test_that("fishing penalty works for a species that defines no trawl depth limit", {
  # Razor clams define fishing_intensity as a binary penalty with no
  # trawl_depth_max. A fished cell made `depth <= NULL` -> logical(0) ->
  # `TRUE && logical(0)` = NA -> `if (NA)` stopped the whole run.
  no_limit <- list(seasonal_overrides = list(), scored = list(
    fishing_intensity = list(rank = 4, type = "binary_penalty", penalty = 0.4)))
  fished   <- .score_row(list(fishing_intensity = 1, depth_m = 30), no_limit)$score
  unfished <- .score_row(list(fishing_intensity = 0, depth_m = 30), no_limit)$score
  expect_equal(unfished, 1)
  expect_equal(fished, 0.6)                        # trawlable at every depth: full penalty
  expect_equal(.score_row(list(fishing_intensity = 1), no_limit)$score, 0.6)   # depth unknown

  # With a limit, behaviour is as before: shallow = full penalty, deep = half.
  with_limit <- list(seasonal_overrides = list(), scored = list(
    fishing_intensity = list(rank = 4, type = "binary_penalty", penalty = 0.4,
                             trawl_depth_max = 25)))
  expect_equal(.score_row(list(fishing_intensity = 1, depth_m = 10), with_limit)$score, 0.6)
  expect_equal(.score_row(list(fishing_intensity = 1, depth_m = 40), with_limit)$score, 0.8)
  expect_equal(.score_row(list(fishing_intensity = 1), with_limit)$score, 0.8)        # depth unknown
  expect_equal(.score_row(list(fishing_intensity = 0, depth_m = 10), with_limit)$score, 1)
})
