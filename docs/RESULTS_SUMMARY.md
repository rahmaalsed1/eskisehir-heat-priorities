# Results summary (all values reproduced by the pipeline)

## Hazard model (LST + vegetation deficit, TOPSIS, 1,149 cells)
- TOPSIS scores of the original URBLYS run reproduced exactly (max. difference ~1e-16).
- Scenario rank correlations: Spearman ρ 0.942–0.997; individual cells moved by up to 436 places.
- Monte Carlo (1,000 draws): 214 cells ever in the top decile, 114 with P ≥ 0.5, **34 with P ≥ 0.9**.
- TOPSIS consensus (top decile in all 3 scenarios): 82 cells.
- Moran's I: LST 0.466, vegetation deficit 0.650, score 0.632 (p = 0.002).
- Gi* hot spots at 95%: 205 cells; 75 of the 82 consensus cells.
- Largest cluster (55 cells) lies in the Eskişehir Organised Industrial Zone, ~11 km SE of the centre.

## Method comparison (WSM, VIKOR, COPRAS vs TOPSIS)
- COPRAS ≈ TOPSIS (Jaccard 0.87–0.90). WSM and VIKOR differ under equal and thermal weights
  (Jaccard 0.36–0.54).
- Cause: normalisation, not aggregation. At 50/50 weights LST carries 23% of the dispersion under
  vector normalisation and 46% under min–max.
- **32 cells** are top decile under all 4 methods × 3 scenarios (all inside the 34 P ≥ 0.9 cells).

## Temporal stability (summers 2020–2026)
- Scenes per summer: 24, 24, 42, 48, 48, 44, 48. Mean urban LST 40.9–44.2 °C (peak 2024).
- Kendall's W = 0.944; between-year ρ 0.902–0.966.
- 65 cells in the top decile every summer; 29 of the 34 robust cells every summer.

## Night-time (MODIS Aqua, summer 2026)
- Robust cells are ~0.94 °C warmer at night than other cells (Mann–Whitney p < 0.001).

## Exposure and risk
- 20.5% of built surface is non-residential; 95 cells are mainly non-residential (industrial corridor).
- Residential correction moves ~91,000 modelled residents out of industrial cells (127k → 35.5k).
- Corrected risk model: **10 robust risk cells** (P ≥ 0.9), ~50,500 residents, none industrial.
- Typology: 7 hazard-and-risk, 27 hazard-only (industrial), 3 risk-only.
- WorldPop age structure has no spatial variation (8.82% aged 65+ in every cell), so sensitivity
  is not yet modelled.
