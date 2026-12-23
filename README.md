# Sentinel-1 velocities at Anza, Morocco

How sensitive is a coastal north–south contrast to radar target density?
This analysis uses 245 ascending VV acquisitions on track 118 from January 2018 to January 2026. Contains modified Copernicus Sentinel data (2018–2026), processed with ISCE2, MiaplPy and MintPy.

## Run
Using Python 3.11 in a clean environment, run

    python -m pip install -r requirements.txt
    python analysis.py

The script writes seven tables and six figures (4–9) under outputs. It tests the 50 m contrast (−0.253 mm/yr), the full-grid contrast (−0.135 mm/yr) and the sign of all 48 fixed-sample weighting experiments. Bootstrap seed 118. Effects are relative LOS velocities, positive toward the satellite. These results cannot establish vertical motion or shoreline retreat.

## Derived inputs
* pixels.csv — masked radar pixels within 100 m of survey points. Zero-based raster row and column, E and N in UTM 29N metres (EPSG 32629), d nearest survey distance in metres, v velocity and sigma formal standard deviation in mm/yr, coh temporal coherence and north sector indicator. Median split of the extent at 3369205.48375534 m.
* grid.csv — archived Lambert cells (EPSG 26192). Centre x and y in metres, n valid pixels, v median mm/yr, distance to nearest survey point in metres and north sector indicator. The cell filter differs from the positive standard deviation filter in pixels.csv.
* spatial_timeseries_summary.csv — acquisition dates and regional LOS displacement percentiles (mm) for the regional sample. Reference date 2022-01-04.

This release starts with derived tables. Raw survey records, full radar arrays, local paths and credentials are excluded. Figures 1–3 require the original spatial inputs. Cite the exact commit. No reuse licence has been assigned yet.

## Terrain analysis
See [Morphometry and radar coverage](morphology/README.md) for the derived 10 m terrain grids, scripts, seven result tables, maps and figures 10–12.
