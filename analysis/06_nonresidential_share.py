"""Step 6. Residential correction input: non-residential share of built surface per cell (GHS-BUILT-S 2025).
Inputs : data/gee_exports/URBLYS_cells_builtS.csv (from gee/03), URBLYS_cells_population.csv
Output : adds nres_share and p_top10_risk_wp to results/03_.../URBLYS_revision_cells_full.csv"""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import *
import numpy as np, pandas as pd
d = pd.read_csv(CELLS_FULL)
b = pd.read_csv(GEE / 'URBLYS_cells_builtS.csv').set_index('cell_id').loc[d.cell_id]
d['nres_share'] = (b.bs_nres_m2 / b.bs_total_m2.replace(0, np.nan)).fillna(0).to_numpy()
print('non-residential share of built surface, all cells:', round(b.bs_nres_m2.sum() / b.bs_total_m2.sum(), 3))
print('cells with non-residential share > 0.5:', int((d.nres_share > 0.5).sum()))

# sensitivity check: same risk model with WorldPop 2020 instead of GHSL 2025 (uncorrected)
p = pd.read_csv(GEE / 'URBLYS_cells_population.csv').set_index('cell_id').loc[d.cell_id]
def tmm(X, w):
    N = (X - X.min(0)) / (X.max(0) - X.min(0)) * np.asarray(w)
    dp = np.sqrt(((N - N.max(0)) ** 2).sum(1)); dm = np.sqrt(((N - N.min(0)) ** 2).sum(1)); return dm / (dp + dm)
def top(s): return set(np.argsort(-s)[:115])
rng = np.random.default_rng(42); X = np.c_[d.LST, d.Vegetation_Deficit, np.log1p(p.pop_wp_2020.to_numpy() / 0.25)]
cnt = np.zeros(len(d))
for w in rng.dirichlet(np.ones(3), 1000): cnt[list(top(tmm(X, w)))] += 1
d['p_top10_risk_wp'] = cnt / 1000
print('WorldPop risk cells P>=0.9:', int((d.p_top10_risk_wp >= 0.9).sum()))
d.to_csv(CELLS_FULL, index=False)
