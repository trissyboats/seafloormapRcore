# Builds data/example_survey.rda and data/example_tolerances.rda.
#
# Both objects are SYNTHETIC. They exist only so that help-page examples can
# run without a species package or a survey file. The survey values come from
# smooth made-up gradients plus noise; they are not measurements and contain
# no species records. The tolerance list describes a fictitious species.
#
# Run from the package root: Rscript data-raw/example_data.R

set.seed(20261204)

# 8 x 8 grid of points (about 280 m apart) off the west coast of Scotland.
# The coordinates only place the grid near a tide gauge so that the tidal
# examples have a gauge to use.
g   <- expand.grid(i = 0:7, j = 0:7)
lat <- 56.400 + g$i * 0.0025
lon <- -5.500 + g$j * 0.0045
n   <- nrow(g)

# Gradients: deeper, saltier, cooler and faster towards the "open" corner
off <- (g$i + g$j) / 14   # 0 (sheltered) .. 1 (open)

depth       <- round(1.5 + 26 * off + stats::rnorm(n, 0, 1.2), 1)
depth       <- pmax(depth, 0.5)
temperature <- round(17 - 5 * off + stats::rnorm(n, 0, 0.3), 2)
salinity    <- round(25 + 10 * off + stats::rnorm(n, 0, 0.4), 2)
current     <- round(pmax(0.03, 0.08 + 0.45 * off + stats::rnorm(n, 0, 0.05)), 3)
oxygen      <- round(7.8 + 0.6 * off + stats::rnorm(n, 0, 0.2), 2)
chlorophyll <- round(pmax(0.2, 4.5 - 3 * off + stats::rnorm(n, 0, 0.4)), 2)
turbidity   <- round(pmax(0.5, 12 - 9 * off + stats::rnorm(n, 0, 1)), 1)
slope       <- round(abs(stats::rnorm(n, 2 + 4 * off, 1.2)), 1)
hardness    <- round(pmin(1, pmax(0, 0.15 + 0.7 * off + stats::rnorm(n, 0, 0.1))), 2)

substrate <- cut(hardness, c(-Inf, 0.2, 0.5, 0.8, Inf),
                 labels = c("soft", "sand", "mixed", "hard"))
substrate <- as.character(substrate)

datetime <- as.POSIXct("2024-06-15 08:00:00", tz = "UTC") +
  (seq_len(n) - 1) * 300   # one point every 5 minutes along the track

example_survey <- data.frame(
  lat                      = lat,
  lon                      = lon,
  date                     = as.Date(datetime),
  datetime                 = datetime,
  depth                    = depth,
  temperature              = temperature,
  salinity                 = salinity,
  current_velocity         = current,
  dissolved_oxygen         = oxygen,
  chlorophyll              = chlorophyll,
  turbidity                = turbidity,
  slope                    = slope,
  substrate_hardness       = hardness,
  substrate                = substrate,
  substrate_hardness_class = substrate,
  stringsAsFactors = FALSE
)

example_tolerances <- list(
  latin_name   = "Exemplum exemplum",
  common_name  = "example species (fictitious)",
  data_quality = "low",
  note         = paste("Fictitious species for help-page examples.",
                       "The values are invented and describe no real organism."),
  exclusions = list(
    temperature      = list(min = 2,  max = 16.8),
    salinity         = list(min = 15, max = 40),
    dissolved_oxygen = list(min = 4)
  ),
  scored = list(
    temperature = list(rank = 1, type = "optimal_range",
                       optimal_min = 14.5, optimal_max = 16,
                       acceptable_min = 11, acceptable_max = 20),
    salinity    = list(rank = 2, type = "optimal_range",
                       optimal_min = 31, optimal_max = 34,
                       acceptable_min = 26, acceptable_max = 37),
    depth       = list(rank = 3, type = "optimal_range",
                       optimal_min = 4, optimal_max = 10,
                       acceptable_min = 1, acceptable_max = 28),
    current_velocity = list(rank = 4, type = "optimal_range",
                            optimal_min = 0.15, optimal_max = 0.3,
                            acceptable_min = 0.03, acceptable_max = 0.7),
    chlorophyll = list(rank = 5, type = "optimal_range",
                       optimal_min = 3, optimal_max = 8,
                       acceptable_min = 0.5, acceptable_max = 20),
    substrate   = list(rank = 6, type = "categorical",
                       scores = c(hard = 1, mixed = 0.8, sand = 0.4,
                                  soft = 0.1, unknown = 0.5))
  ),
  seasonal_overrides = list()
)

usethis_available <- requireNamespace("usethis", quietly = TRUE)
if (usethis_available) {
  usethis::use_data(example_survey, example_tolerances,
                    overwrite = TRUE, compress = "xz")
} else {
  dir.create("data", showWarnings = FALSE)
  save(example_survey, file = "data/example_survey.rda", compress = "xz")
  save(example_tolerances, file = "data/example_tolerances.rda", compress = "xz")
}
