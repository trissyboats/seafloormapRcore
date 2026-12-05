## Resubmission

This is version 0.1.1, sent to replace 0.1.0, which is still in the
incoming queue (newbies) and has not been reviewed. Please review this
version instead of 0.1.0.

While preparing the packages that depend on this one, I found that
`check_exclusions()` silently ignored any exclusion limit it did not know by
name (pH, calcium, ammonia, depth, required host fish, excluded sediments,
and a temperature limit given as `water_temperature`). Sites outside those
limits were scored instead of excluded, so the dependent species packages
would have given wrong results for 45 species. 0.1.1 applies every limit,
with tests; sites inside every limit score exactly as in 0.1.0. Replacing
0.1.0 now means no version with this bug is published.

## R CMD check results

0 errors | 0 warnings | 1 note

* This is a new submission.
* Possibly misspelled words in DESCRIPTION: "JONSWAP" (the Joint North Sea
  Wave Project wave spectrum), "sessile" / "Sessile" (organisms fixed to the
  seabed), "et al." (in the Roberts et al. citation) and "profiler" (in
  "current-profiler", an acoustic instrument that measures water currents)
  are spelled correctly.

## Test environments

- Local macOS 26.6.2 (aarch64-apple-darwin20), R version 4.4.2 (2024-10-31),
  `R CMD check --as-cran` (including `--run-donttest`) on the built tarball:
  0 errors, 0 warnings. Notes from this machine only: suggested package 'oce'
  not installed, no network clock, and the macOS HTML checker not
  recognising HTML5.
- win-builder, R 4.6.2 (2026-10-29 ucrt): 1 NOTE (new submission and the
  spellings above)
- win-builder, R Under development (2026-11-17 r90926 ucrt): 1 NOTE (new
  submission and the spellings above)

## Submission notes

seafloormapRcore is the shared engine behind a family of habitat-suitability
packages, one per group of sessile marine species. It holds no species
tolerance tables of its own; those come from the species packages. The
oyster package, oystermapR, is already on CRAN and does not depend on this
package. The other species packages will be submitted one at a time after
this one, as each depends on it.

**Examples.** The package ships small synthetic example data
(`example_survey`, `example_tolerances`; script in `data-raw/`) so that the
examples run without a species package. `\dontrun{}` is used only where an
example needs internet access, a personal Copernicus Marine account, or a
binary instrument file read through the optional 'oce' package. The
`generate_report()` example is in `\donttest{}` because it renders an HTML
report with Pandoc and needs oystermapR.

**Data.** `R/sysdata.rda` holds tidal harmonic constants adapted from
TICON-4 (CC BY 4.0, <doi:10.17882/109129>). Attribution, the changes made and
the original data providers are listed in `inst/COPYRIGHTS` and
`inst/LICENSES-DATA.md`.

**Files written.** Functions that write files take an explicit output path;
examples and tests write only to `tempdir()`. Saved Bayesian tolerance
updates default to `tools::R_user_dir("seafloormap", "data")`, and only when
the user calls `save_tolerance_update()`.

Reverse dependencies: none.
