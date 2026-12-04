# seafloormapRcore

<!-- badges: start -->
<!-- badges: end -->

The shared engine behind the seafloormapR family of habitat-suitability
packages (oystermapR, musselmapR, seagrassmapR and others). It scores
survey data against a species tolerance table and writes the result as a
table, a GeoTIFF or a QGIS style.

The engine holds no species data. Each species package supplies tolerance
tables and a thin `predict_<species>()` wrapper; this package does the
scoring, the exclusions, the seasonal overrides and the exports.

## What it does

- **Scoring**: hard exclusions plus rank-weighted per-variable scores
  (`predict_suitability()`), or evidence-weighted scores with per-location
  confidence (`weighting = "evidence"`).
- **Physical modules**: wave exposure (JONSWAP fetch), sediment stability
  (Shields), tidal inundation, light at depth.
- **Risk overlays**: predation, disease, harmful algal blooms, human
  disturbance.
- **Validation**: spatial block cross-validation, permutation importance,
  sensitivity curves, comparison against presence records.
- **Sensor input**: ADCP, CTD and sounding readers; tide reduction to chart
  datum.
- **Export**: GeoTIFF, contours and QGIS `.qml` styles.

## Installation

```r
# Development version
# install.packages("remotes")
remotes::install_github("trissyboats/seafloormapRcore")
```

## Example

Most users call a species package. To use the engine directly, pass it a
tolerance list:

```r
library(seafloormapRcore)

tol <- list(
  latin_name  = "Exemplum exemplum",
  common_name = "Example species",
  exclusions  = list(temperature = list(min = 2, max = 26)),
  scored = list(
    temperature = list(rank = 1, type = "optimal_range",
                       optimal_min = 12, optimal_max = 20,
                       acceptable_min = 5, acceptable_max = 26),
    salinity    = list(rank = 2, type = "optimal_range",
                       optimal_min = 25, optimal_max = 35,
                       acceptable_min = 15, acceptable_max = 40)
  ),
  seasonal_overrides = list()
)

survey <- data.frame(
  lat = c(50.30, 50.31, 50.32), lon = c(-4.15, -4.16, -4.17),
  date = "2024-06-01",
  temperature = c(15, 24, 29), salinity = c(33, 30, 34)
)

res <- predict_suitability(survey, tol, species = "example", contours = FALSE)
res[, c("temperature", "excluded", "suitability", "suitability_class")]
#>   temperature excluded suitability suitability_class
#> 1          15    FALSE      1.0000              High
#> 2          24    FALSE      0.5556          Moderate
#> 3          29     TRUE      0.0000          Excluded
```

## Live environmental data

`fetch_live_environmental_data()` can pull temperature, salinity and other
layers from Copernicus Marine. Each user needs their own free account
(<https://data.marine.copernicus.eu/register>); put the login in
`~/.Renviron` as `CMEMS_USERNAME` and `CMEMS_PASSWORD`, never in a script.

## Data and licences

The package code is GPL (>= 3). The tide-gauge constants in `R/sysdata.rda`
are adapted from TICON-4 (CC BY 4.0); see `inst/COPYRIGHTS` and
`inst/LICENSES-DATA.md`.

## Contributing

Bug reports and questions are welcome as
[GitHub issues](https://github.com/trissyboats/seafloormapRcore/issues).
Pull requests are not being accepted for now.

## Citation

Run `citation("seafloormapRcore")`.
