# Morphometry and the spatial support of radar velocities

The analysis uses only derived observations. The repository root contains data/pixels.csv. The terrain tables contain occupied 10 m UTM zone 29N cell centres (EPSG 32629), point counts and median survey heights rounded to 0.01 m. Rounding does not describe measurement precision. Elevations use the survey field Z_ngm. Vertical control and survey date need independent documentation.

## Reproduction from the repository root

    python -m pip install -r requirements.txt
    python morphology/analysis.py --out replicated
    python morphology/test_results.py replicated

Python 3.11. Use a new output folder to keep the committed tables intact. Reproducing this stage does not require an external drive. For authorised users of the source records only, prepare.py takes the survey CSV and the QC JSON as positional arguments and rewrites the two derived terrain tables. It expects id, code_norm, E_utm29, N_utm29, Z_ngm and the QC list ids_fautes_suspectes. Never commit these source files.

## Interpretation and units

The 1,045 natural-ground records (tn) yield terrain_all.csv. Removing three QC candidates before aggregation yields terrain_screened.csv (1,042 records, principal analysis). Cells are assigned by floor division on a grid anchored at projected zero. No raw coordinates or survey IDs are supplied. Empty cells are not interpolated. Each occupied cell has equal weight. North starts at 3369205.48375534 m.

At each occupied centre fit a local least-squares plane to at least eight occupied cells, with no azimuth gap of 180 degrees or more and a smaller-to-larger coordinate covariance eigenvalue ratio of at least 0.15. Neighbourhoods may cross the sector boundary. Match each radar pixel to its closest occupied centre within the specified radius before excluding unsupported slopes. The LOS value for the cell is the median of assigned pixels. There is no requirement that the scatterer be on natural ground.

* cell_metrics.csv — screened cells with 40 m plane radius and 15 m match distance. n is neighbourhood size, zfit_m the centre prediction, dz_de and dz_dn gradients, slope_deg the local angle, relief_m the P90 minus P10 elevation, rms_m the root mean square residual. pixels counts matches, distance_m is median offset and los is relative ascending velocity in mm/yr. Blank means unavailable.
* terrain_summary.csv — sector statistics across fit radii and QC scenarios. Elevations refer to all occupied cells. Slopes, relief and residuals refer to valid planes.
* association.csv — match and radius in metres. rho_z uses all matched cells. rho_slope and rho_relief use paired_planes only.
* coverage.csv — elevation classes in metres include the lower bound only. Coverage is a fraction of occupied cells.
* slope_classes.csv — slope_deg is the lower edge of a five-degree bin. Median is in mm/yr.
* strip_check.csv — omit one northing band after matching, keeping neighbouring plane fits fixed. Start and width in metres.
* rank_components.csv — within and between contributions to pooled Spearman correlation using global midranks. Sector correlations instead rank within each sector.
* Fig10–12 — English vector figures. analysis.py also generates high-resolution PNG files.

No rate of erosion, volumetric change or vertical motion is inferred. Neighbourhoods overlap, and sampling is uneven. The sensitivity results are descriptive.

