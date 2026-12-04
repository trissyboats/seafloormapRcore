# seafloormapRcore 0.1.1

## Results change for 45 of 141 species

`check_exclusions()` ignored every exclusion key it did not know by name, so
sites outside these limits were scored instead of excluded. It now applies
them. Results change only for sites that break one of these limits; every
other site scores exactly as in 0.1.0.

* `water_temperature` is read as the general temperature limit when a
  species gives no `temperature` limit (33 species, mostly freshwater
  mussels, mangroves and salt marsh). A freshwater pearl mussel site at
  27 C, above its 25 C maximum, scored High in 0.1.0; it is now excluded.
* Any other key is applied to the column of the same name: `min` / `max`
  limits (`ph`, `calcium`, `ammonia`, `depth`, `par_at_depth`),
  `required = TRUE` (`host_fish_present`), `excluded` category lists
  (`sediment_type`) and `active = TRUE` (`hab_closure`). Keys whose column
  is missing are skipped with one warning naming them.
* `wave_exposure` now also applies a minimum significant wave height
  (`min_hs_m`, used by the two *Pollicipes* species) to an `hs` or
  `wave_height` column.
* Limit fields spelt with a unit (`min_pct`, `max_pct`, `min_mol_m2_d`,
  `min_omega_arag`) are named explicitly. They were already applied, but
  only through R's partial matching of `$`; results do not change.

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
