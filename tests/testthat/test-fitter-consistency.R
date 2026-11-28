# The Bayesian update in core cannot run end to end without a species pack that
# provides get_species_tolerances(), so these test its pure pieces against the
# scorer in this package, using a hand-built tolerance object.

.tols <- function() {
  list(
    seasonal_overrides = list(),
    scored = list(
      temperature = list(rank = 1, type = "optimal_range", optimal_min = 10, optimal_max = 20,
                         poor_min = 5, acceptable_min = 8, acceptable_max = 23, poor_max = 25,
                         absolute_max = 26),
      salinity = list(rank = 5, type = "optimal_range", optimal_min = 25, optimal_max = 33,
                      poor_min = 15, acceptable_min = 20, absolute_max = 40)
    )
  )
}
.deployed <- function(tl, ev) {
  vapply(seq_along(ev$temperature), function(i)
    .score_row(list(temperature = ev$temperature[i], salinity = ev$salinity[i]), tl)$score,
    numeric(1))
}

test_that(".fit_suitability equals the deployed scorer, 1/rank weights included", {
  tl <- .tols(); set.seed(1); n <- 60
  ev <- list(temperature = runif(n, 5, 27), salinity = runif(n, 12, 40))
  theta <- c(0, 4, 10, 20, 25, 33)
  expect_equal(.fit_suitability(theta, c("temperature", "salinity"), tl, ev),
               .deployed(tl, ev), tolerance = 1e-4)      # .score_row rounds to 4 dp
})

test_that(".params_at scales shoulders with the optimum and leaves hard limits", {
  p <- .tols()$scored$temperature
  same <- .params_at(p, 10, 20)
  expect_equal(same[c("poor_min", "acceptable_min", "acceptable_max", "poor_max")],
               p[c("poor_min", "acceptable_min", "acceptable_max", "poor_max")])
  wide <- .params_at(p, 8, 22)                    # width 10 -> 14: shoulders scale by 1.4
  expect_equal(wide$poor_min, 8 - (10 - 5) * 1.4)
  expect_equal(wide$acceptable_max, 22 + (23 - 20) * 1.4)
  expect_equal(wide$absolute_max, 26)
})

test_that("shifting the optimum moves the fitted curve as the deployed one moves", {
  tl <- .tols(); set.seed(2); n <- 60
  ev <- list(temperature = runif(n, 5, 27), salinity = runif(n, 12, 40))
  shifted <- tl
  shifted$scored$temperature <- .params_at(tl$scored$temperature, 13, 19.5)
  shifted$scored$salinity    <- .params_at(tl$scored$salinity, 27, 33)
  expect_equal(.fit_suitability(c(0, 4, 13, 19.5, 27, 33), c("temperature", "salinity"), tl, ev),
               .deployed(shifted, ev), tolerance = 1e-4)
})
