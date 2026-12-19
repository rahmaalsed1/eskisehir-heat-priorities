# Weight-robust heat-intervention priorities for Eskişehir, Türkiye

[![DOI](https://zenodo.org/badge/github/1503141998.svg)](https://doi.org/10.5281/zenodo.25415732)

Data, code and figures for the manuscript

> Mohamed, R. (2026). *Weight-robust spatial prioritisation of urban heat-resilience interventions in a
> semi-arid city: Evidence from Eskişehir, Türkiye.* Manuscript submitted to *Sustainable Cities and Society*.

The study ranks 1,149 urban cells (500 m grid) of the Tepebaşı and Odunpazarı districts by summer land
surface temperature and vegetation deficit with TOPSIS, and tests how robust the priorities are to
criterion weights (three scenarios and 1,000 Monte Carlo draws), to the multi-criteria method (TOPSIS,
WSM, VIKOR, COPRAS), to the normalisation scheme and to the year (summers 2020–2026). A risk extension
adds residential population corrected for non-residential buildings.

| | |
|---|---|
| Study area | Tepebaşı + Odunpazarı districts, Eskişehir (~2,538 km²) |
| Unit of analysis | 1,149 urban cells, 500 m grid, EPSG:32636 (built-up fraction ≥ 0.10) |
| Hazard criteria | built-surface LST (Landsat 8/9 C2 L2), vegetation deficit (1 − normalised NDVI) |
| Exposure criterion | residential population (GHS-POP 2025 × residential share of GHS-BUILT-S 2025) |
| Period | summer (June–August) 2026; stability test 2020–2026 |

## Folder structure

```
eskisehir-heat-priorities/
├─ gee/                         Google Earth Engine scripts (run in the Code Editor)
│  ├─ 01_landsat_lst_ndvi_summer2026.js   original LST / NDVI / Dynamic World workflow
│  ├─ 02_revision_exports_2020_2026.js    7 summers, population, MODIS, MGM stations
│  └─ 03_nonresidential_built_surface.js  GHS-BUILT-S residential vs non-residential
├─ data/
│  ├─ original_pipeline/        tables from the first URBLYS run (decision matrix, scenarios, clusters, districts)
│  └─ gee_exports/              CSV exports of gee/02 and gee/03
├─ analysis/                    Python pipeline, run in numerical order (paths.py holds all paths)
├─ results/
│  ├─ 01_hazard_topsis/         1,149 cells: TOPSIS, Monte Carlo P(top 10%), Gi*, coordinates
│  ├─ 02_method_comparison/     TOPSIS vs WSM / VIKOR / COPRAS
│  ├─ 03_temporal_exposure_risk/ 7-summer stability, MODIS, exposure and risk model
│  └─ gis/URBLYS_Results_500m.gpkg   styled layers for QGIS
├─ figures/
│  ├─ fig_*.py                  scripts for Figures 1, 2, 5–9
│  ├─ output/                   generated figures (300 dpi)
│  └─ qgis_exports/             Figures 3a, 3b, 4 exported from the QGIS project
├─ qgis/                        QGIS 3.44 project (v2 layouts) and PyQGIS helper
└─ docs/                        results summary and next steps
```

## Reproducing the results

Requirements: Python ≥ 3.10 with `numpy`, `pandas`, `scipy`, `matplotlib`
(no GDAL/geopandas needed; projections are computed in code).

```bash
cd eskisehir-heat-priorities
pip install -r requirements.txt
python analysis/01_hazard_topsis_robustness.py     # TOPSIS check, scenarios, Monte Carlo, Moran, Gi*
python analysis/02_add_coordinates_clusters.py     # lat/lon, cluster centroids
python analysis/03_mcda_method_comparison.py       # WSM, VIKOR, COPRAS vs TOPSIS
python analysis/04_temporal_exposure_pipeline.py   # 2020–2026 stability, population, MODIS
python analysis/05_stability_and_night_summary.py  # persistence, night-time tests
python analysis/06_nonresidential_share.py         # residential correction input
python analysis/07_risk_model.py                   # hazard + exposure risk model, typology
python analysis/08_make_geopackage.py              # results/gis/URBLYS_Results_500m.gpkg
python figures/fig_1_2_5_6.py; python figures/fig_7_method_comparison.py
python figures/fig_8_multiyear_stability.py; python figures/fig_9_risk_typology.py
```

The whole pipeline was re-run from an empty `results/` and `figures/output/` folder on 17 December 2026.
Every table and json file was reproduced with identical values (the column order of
`URBLYS_revision_cells_full.csv` depends on the order in which steps 04–07 are run). Random steps use seed 42.

To refresh the satellite inputs, run `gee/02` and then `gee/03` (paste it below `gee/02`) in
the Earth Engine Code Editor, export the CSVs to Drive, and copy them into `data/gee_exports/`.
The `gee/02` console prints a check value (mean 2026 built-surface LST of the cells, 41.88 °C).

### QGIS project

`qgis/URBLYS_Eskisehir_Heat_Resilience_v2.qgz` holds the map layouts of Figures 3a, 3b and 4. The 30 m
GeoTIFF layers it points to are not stored here because of their size; they are produced by
`gee/01_landsat_lst_ndvi_summer2026.js` (export to Drive) and should be placed in the folders that
the project expects, or re-linked in QGIS with *Handle Unavailable Layers*. The vector results for QGIS
are in `results/gis/URBLYS_Results_500m.gpkg`.

## Key output columns (`results/03_temporal_exposure_risk/URBLYS_revision_cells_full.csv`)

| Column | Meaning |
|---|---|
| `LST`, `Vegetation_Deficit` | hazard criteria, summer 2026 |
| `score_equal`, `p_top10` | equal-weight TOPSIS score; Monte Carlo probability of being in the top decile |
| `GiZ` | Getis–Ord Gi* z-score of the hazard score |
| `method_robust` | 1 = top decile under TOPSIS, WSM, VIKOR and COPRAS in all 3 scenarios (32 cells) |
| `top_decile_years` | number of summers 2020–2026 in the top decile (0–7) |
| `MODIS_day`, `MODIS_night` | mean summer 2026 MODIS Aqua LST (°C) |
| `nres_share` | non-residential share of built surface (GHS-BUILT-S 2025) |
| `pop_res_density` | residential population per km², GHSL corrected by `nres_share` |
| `p_risk_res`, `risk_score_res` | risk model (LST + VD + log residential density): P(top 10%) and equal-weight score |
| `typology` | hazard and risk / hazard only / risk only / other (P ≥ 0.9) |

`URBLYS_revision_results.json` also contains an exploratory exposure model on uncorrected
population with vector normalisation; it is superseded by the corrected model in `risk.json`.

## Data sources and licences

Landsat 8/9 Collection 2 (USGS, public domain); Dynamic World V1 (Google/WRI, CC BY 4.0);
GHS-POP and GHS-BUILT-S R2023A (European Commission JRC, CC BY 4.0); WorldPop age structure
(CC BY 4.0); MODIS MYD11A1 v061 (NASA LP DAAC, public domain). All were accessed through
Google Earth Engine. District boundaries come from the original URBLYS run.

See `docs/RESULTS_SUMMARY.md` for the main numbers.

## Licence

- Code (`analysis/`, `figures/*.py`, `gee/`, `lib/`, `qgis/*.py`): MIT License, see `LICENSE`.
- Result tables, figures and the QGIS project: Creative Commons Attribution 4.0 (CC BY 4.0),
  see `LICENSE-DATA.md`. The input satellite products keep their own licences (listed above).

## How to cite

Please cite the article (details will be added on publication) and this repository:

> Mohamed, R. (2026). *Weight-robust heat-intervention priorities for Eskişehir, Türkiye: Data and code* (Version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25415733

The DOI 10.5281/zenodo.25415732 always points to the latest version. See also `CITATION.cff`.

## Contact

Rahma Mohamed, Department of Architecture, Eskişehir Technical University —
rahmamohamed@ogr.eskisehir.edu.tr — ORCID 0009-0006-4654-1891
