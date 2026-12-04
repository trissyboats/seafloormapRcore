# seafloormapRcore 0.1.0

* First public release. The engine was split out of oystermapR so that all
  species packages share one implementation of scoring, exclusions,
  seasonal overrides, evidence weighting, validation and export.
* `sensitivity_analysis()`, `update_species_tolerances()` and
  `generate_summary_pdf()` look up a species key through whichever species
  package is attached, and stop with a clear message if none is. They also
  accept a tolerance list in place of the key.
* New example data, `example_survey` and `example_tolerances`, both
  synthetic. Help-page examples now run on them; only those that need
  internet access, a login or an instrument binary file are not run.

* `generate_report()` is for oyster species only: its report template is part
  of oystermapR. That package and the ones the HTML report uses (plotly,
  scales, htmlwidgets, leaflet) are now declared in Suggests, and the function
  checks for oystermapR first with a clear message.

## Fixes made before release

These were found while writing runnable examples. They change results only
where the old code was wrong.

* `assess_gear_feasibility()` reversed the sign of depth, although the
  documented convention is positive = subtidal. Every subtidal location failed
  every subtidal gear type.
* `assess_gear_feasibility()` and `identify_resilient_sites()` stopped with a
  message-formatting error when `verbose = TRUE` (the default).
* `score_settlement()` failed on a raw survey, the input its help page
  shows. It now applies the settlement exclusion limits first. Input that has
  already been through `predict_suitability()` is scored as before.
* `sensitivity_analysis()` took the numeric median of categorical variables
  (such as substrate) for its background row. That gave NA, which was then
  scored as "unknown" (0.5). It now uses the most common category.
* Copernicus Marine access uses each user's own login, read from
  `~/.Renviron`.
