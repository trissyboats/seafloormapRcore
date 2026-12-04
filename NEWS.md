# seafloormapRcore 0.1.0

* First public release. The engine was split out of oystermapR so that all
  species packages share one implementation of scoring, exclusions,
  seasonal overrides, evidence weighting, validation and export.
* `sensitivity_analysis()`, `update_species_tolerances()` and
  `generate_summary_pdf()` look up a species key through whichever species
  package is attached, and stop with a clear message if none is.
* Copernicus Marine access uses each user's own login, read from
  `~/.Renviron`.
