# Data shipped with seafloormapRcore

| File | Contents | Source | Licence |
|---|---|---|---|
| `R/sysdata.rda` (`.harmonic_ports`) | Harmonic constants (22 constituents) for a subset of European coastal tide gauges, amplitudes in metres, phases 0-360 degrees, derived datum offset | Hart-Davis M, Dettmering D, Seitz F (2025). TICON-4: TIdal CONstants based on GESLA-4 sea-level records. SEANOE. <https://doi.org/10.17882/109129> | CC BY 4.0. Changes are listed in `inst/COPYRIGHTS`. TICON-4 is derived from GESLA-4 records; see note below. |

The script that builds the table is `data-raw/build_tide_gauges.R` in the
source repository (not in the CRAN tarball).

**Licence check (4 Dec 2026).** TICON-4 and GESLA-4 are both CC BY 4.0, which the
FSF lists as compatible with the GPL. The three GESLA providers that restrict
commercial use (CMEMS, University of Zagreb, City of Venice) are excluded by
the build script, so none of the 316 gauges comes from them; the Italian gauges
are ISPRA records. Full attribution, provider by provider, is in
`inst/COPYRIGHTS`. One point the published terms do not settle: whether
provider conditions carry over to derived harmonic constants. The TICON-4
authors (DGFI-TUM) could confirm this.

No species occurrence records, survey data or protected-area data are
included in this package.
