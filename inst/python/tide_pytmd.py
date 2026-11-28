"""Tide height above mean sea level at given positions and UTC times, with pyTMD.

Usage: python tide_pytmd.py IN.csv OUT.csv MODEL DIRECTORY CUTOFF_KM
IN.csv has columns lat, lon, utc (ISO 8601 without offset). OUT.csv has tide_m,
one row per input row; "nan" where the model does not cover a point.

The call follows pyTMD.compute.tide_elevations with type="drift" (one position
per time). It has not been run against a real pyTMD installation by this
package's tests; they use a stand-in.
"""
import csv
import sys

import numpy as np
import pyTMD.compute


def main(src, dst, model, directory, cutoff):
    with open(src, newline="") as handle:
        rows = list(csv.DictReader(handle))
    lon = np.array([float(r["lon"]) for r in rows])
    lat = np.array([float(r["lat"]) for r in rows])
    when = np.array([r["utc"] for r in rows], dtype="datetime64[ms]")
    tide = pyTMD.compute.tide_elevations(
        lon, lat, when, directory=directory, model=model, type="drift",
        standard="datetime", method="linear", extrapolate=True,
        cutoff=float(cutoff))
    tide = np.ma.filled(np.ma.asarray(tide, dtype=float), np.nan).ravel()
    if tide.size != len(rows):
        raise SystemExit("pyTMD returned %d values for %d points" % (tide.size, len(rows)))
    with open(dst, "w", newline="") as handle:
        out = csv.writer(handle)
        out.writerow(["tide_m"])
        out.writerows([[repr(float(v))] for v in tide])


if __name__ == "__main__":
    main(*sys.argv[1:6])
