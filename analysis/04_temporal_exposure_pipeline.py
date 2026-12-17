"""Step 4. Seven-summer stability (2020-2026), population exposure, MODIS day/night LST.
Inputs : data/gee_exports/URBLYS_cells_multiyear.csv, URBLYS_ndvi_minmax.csv,
         URBLYS_cells_population.csv, URBLYS_cells_modis2026.csv  (from gee/02)
         optional: MGM station CSV (columns station_id, date, utc_time, T_air) as first argument,
         together with data/gee_exports/URBLYS_station_scenes.csv
Outputs: results/03_temporal_exposure_risk/URBLYS_revision_cells.csv, URBLYS_ranks_by_year.csv,
         URBLYS_revision_results.json"""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import *
import sys, os, json, numpy as np, pandas as pd
from scipy import stats
from scipy.spatial import cKDTree

GEE, OUT = str(GEE), str(R3)
MGM = sys.argv[1] if len(sys.argv) > 1 else None   # optional MGM air-temperature CSV
os.makedirs(OUT, exist_ok=True)
base = pd.read_csv(BASE)
K = len(base); TOP = int(round(0.10 * K)); rng = np.random.default_rng(42)
R = {}                                                     # numeric results for the manuscript

def topsis(X, w):
    V = X / np.sqrt((X ** 2).sum(0)) * np.asarray(w)
    dp = np.sqrt(((V - V.max(0)) ** 2).sum(1)); dm = np.sqrt(((V - V.min(0)) ** 2).sum(1))
    return dm / (dp + dm)
def topsis_mm(X, w):
    N = (X - X.min(0)) / (X.max(0) - X.min(0)) * np.asarray(w)
    dp = np.sqrt(((N - N.max(0)) ** 2).sum(1)); dm = np.sqrt(((N - N.min(0)) ** 2).sum(1))
    return dm / (dp + dm)
def rank(s): return stats.rankdata(-s, method='min')
def topset(s): return set(np.argsort(-s)[:TOP])
def jac(a, b): return len(a & b) / len(a | b)

# ---------------- POINT 2: MULTI-YEAR STABILITY ----------------
my = pd.read_csv(f'{GEE}/URBLYS_cells_multiyear.csv')
mm = pd.read_csv(f'{GEE}/URBLYS_ndvi_minmax.csv').set_index('year')
my = my.merge(mm[['ndvi_min', 'ndvi_max']], left_on='year', right_index=True)
my['VD'] = 1 - (my.NDVI - my.ndvi_min) / (my.ndvi_max - my.ndvi_min)
years = sorted(my.year.unique())
R['scenes_per_year'] = mm.n_scenes.to_dict()
L = my.pivot(index='cell_id', columns='year', values='LST_built').loc[base.cell_id]
V = my.pivot(index='cell_id', columns='year', values='VD').loc[base.cell_id]
# reproduction check for 2026 against the submitted values
R['check_2026_LST_r'] = float(stats.pearsonr(L[2026], base.LST)[0])
R['check_2026_LST_maxabs'] = float(np.nanmax(np.abs(L[2026].to_numpy() - base.LST.to_numpy())))
R['check_2026_VD_r'] = float(stats.pearsonr(V[2026], base.Vegetation_Deficit)[0])
yr_rank, yr_top = {}, {}
for y in years:
    ok = L[y].notna() & V[y].notna()
    s = np.full(K, np.nan); s[ok.values] = topsis(np.c_[L[y][ok], V[y][ok]], [.5, .5])
    s = np.nan_to_num(s, nan=-1)
    yr_rank[y] = rank(s); yr_top[y] = topset(s)
RK = pd.DataFrame(yr_rank, index=base.cell_id)
rho = RK.corr(method='spearman')
R['interannual_spearman_min'] = float(rho.where(~np.eye(len(years), dtype=bool)).min().min())
R['interannual_spearman_mean'] = float(rho.where(~np.eye(len(years), dtype=bool)).stack().mean())
# Kendall's W across years
r = RK.to_numpy(); m_ = r.shape[1]; Ri = r.sum(1)
R['kendall_W_years'] = float(12 * ((Ri - Ri.mean()) ** 2).sum() / (m_ ** 2 * (K ** 3 - K)))
freq = np.zeros(K)
for y in years: freq[list(yr_top[y])] += 1
base['top_decile_years'] = freq
R['cells_top_all_years'] = int((freq == len(years)).sum())
R['cells_top_ge5_years'] = int((freq >= 5).sum())
cons = (base.p_top10 >= 0.9).to_numpy()
R['robust34_persistent_ge5'] = int((cons & (freq >= 5)).sum())
R['jaccard_2026_vs_each'] = {int(y): jac(yr_top[2026], yr_top[y]) for y in years}
R['LST_mean_by_year'] = L.mean().round(2).to_dict()

# ---------------- POINT 1: EXPOSURE AND SENSITIVITY ----------------
pop = pd.read_csv(f'{GEE}/URBLYS_cells_population.csv').set_index('cell_id').loc[base.cell_id]
base['pop_density'] = pop.pop_ghsl_2025.to_numpy() / 0.25                    # persons per km2
base['share65'] = (pop.pop65_wp_2020 / pop.pop_wp_2020.replace(0, np.nan)).fillna(0).to_numpy()
R['total_pop_ghsl'] = float(pop.pop_ghsl_2025.sum())
R['corr'] = {f'{a}~{b}': float(stats.spearmanr(base[a], base[b])[0])
             for a, b in [('LST', 'pop_density'), ('LST', 'share65'), ('Vegetation_Deficit', 'pop_density'),
                          ('pop_density', 'share65')]}
share_big = base.share65[pop.pop_wp_2020.to_numpy() > 50]
R['share65_sd_cells_pop_gt50'] = float(share_big.std()); R['share65_mean'] = float(share_big.mean())
# WorldPop age structure is constant within the study area -> not a usable sensitivity criterion
crit = ['LST', 'Vegetation_Deficit', 'pop_density'] if share_big.std() < 1e-3 else ['LST', 'Vegetation_Deficit', 'pop_density', 'share65']
R['criteria_used'] = crit
X4 = base[crit].to_numpy(float) + 1e-9
nc = len(crit); names = {'LST': 'Hazard-led', 'Vegetation_Deficit': 'Vegetation-led', 'pop_density': 'Exposure-led', 'share65': 'Sensitivity-led'}
scen4 = {'Equal': [1 / nc] * nc}
for j, c in enumerate(crit):
    w = [0.5 / (nc - 1)] * nc; w[j] = 0.5; scen4[names[c]] = w
S4 = {k: topsis(X4, w) for k, w in scen4.items()}
T4 = {k: topset(s) for k, s in S4.items()}
cons4 = set.intersection(*T4.values())
R['consensus_4crit'] = len(cons4)
two = set(np.where(cons)[0])
R['overlap_4crit_consensus_with_2crit_robust34'] = len(cons4 & two)
R['jaccard_equal4_vs_equal2'] = jac(T4['Equal'], topset(base.score_equal.to_numpy()))
# Monte Carlo on the simplex (flat Dirichlet), 1,000 draws
W = rng.dirichlet(np.ones(nc), 1000); cnt = np.zeros(K)
for w in W: cnt[list(topset(topsis(X4, w)))] += 1
base['p_top10_4crit'] = cnt / 1000
R['mc4_p_ge_0_9'] = int((base.p_top10_4crit >= 0.9).sum()); R['mc4_p_ge_0_5'] = int((base.p_top10_4crit >= 0.5).sum())
# effective weights: share of normalised-score spread carried by each criterion
Vn = X4 / np.sqrt((X4 ** 2).sum(0)); sd = Vn.std(0)
R['effective_share_equal_weights_vector_norm'] = dict(zip(crit, (sd / sd.sum()).round(3).tolist()))
# normalisation sensitivity (point 4 finding): min-max TOPSIS on the same 4 criteria
S4mm = {k: topsis_mm(X4, w) for k, w in scen4.items()}
R['jaccard_4crit_vector_vs_minmax'] = {k: jac(T4[k], topset(S4mm[k])) for k in scen4}
R['consensus_4crit_minmax'] = len(set.intersection(*[topset(v) for v in S4mm.values()]))
R['consensus_4crit_both_norms'] = len(cons4 & set.intersection(*[topset(v) for v in S4mm.values()]))
# Gi* on the equal-weight 4-criterion score
xy = base[['center_x', 'center_y']].to_numpy(); Wm = np.zeros((K, K))
for a, b in cKDTree(xy).query_pairs(r=750): Wm[a, b] = Wm[b, a] = 1
Ws = Wm + np.eye(K); x = S4['Equal']; xb = x.mean(); s_ = np.sqrt((x ** 2).mean() - xb ** 2); wi = Ws.sum(1)
base['GiZ_4crit'] = (Ws @ x - xb * wi) / (s_ * np.sqrt((K * (Ws ** 2).sum(1) - wi ** 2) / (K - 1)))
R['gi4_hot95'] = int((base.GiZ_4crit >= 1.96).sum())
base['score4_equal'] = S4['Equal']; base['consensus4'] = 0
base.loc[base.index[list(cons4)], 'consensus4'] = 1

# ---------------- POINT 3: LST vs AIR TEMPERATURE ----------------
mo = pd.read_csv(f'{GEE}/URBLYS_cells_modis2026.csv').set_index('cell_id').loc[base.cell_id]
base['MODIS_day'] = mo.MODIS_day.to_numpy(); base['MODIS_night'] = mo.MODIS_night.to_numpy()
ok = base.MODIS_night.notna()
R['landsat_vs_modis_day_r'] = float(stats.pearsonr(base.LST[ok], base.MODIS_day[ok])[0])
R['landsat_vs_modis_night_r'] = float(stats.pearsonr(base.LST[ok], base.MODIS_night[ok])[0])
R['top_vs_rest_night_diff'] = float(base.MODIS_night[ok & (base.p_top10 >= 0.9)].mean()
                                    - base.MODIS_night[ok & (base.p_top10 < 0.9)].mean())
if MGM and os.path.exists(f'{GEE}/URBLYS_station_scenes.csv'):
    sc = pd.read_csv(f'{GEE}/URBLYS_station_scenes.csv'); air = pd.read_csv(MGM)
    j = sc.merge(air, on=['station_id', 'date'])
    R['station_pairs'] = len(j)
    R['station_LST_Tair_r'] = float(stats.pearsonr(j.LST_landsat, j.T_air)[0])
    R['station_LST_minus_Tair_mean'] = float((j.LST_landsat - j.T_air).mean())
    if {'urban', 'rural'} <= set(j.type):
        p = j.pivot_table(index='date', columns='type', values=['LST_landsat', 'T_air'])
        d_lst = p['LST_landsat']['urban'] - p['LST_landsat']['rural']; d_air = p['T_air']['urban'] - p['T_air']['rural']
        R['urban_rural_dLST_mean'] = float(d_lst.mean()); R['urban_rural_dTair_mean'] = float(d_air.mean())
        R['dLST_dTair_r'] = float(stats.pearsonr(d_lst.dropna(), d_air.dropna())[0]) if d_lst.notna().sum() > 2 else None

base.to_csv(f'{OUT}/URBLYS_revision_cells.csv', index=False)
RK.to_csv(f'{OUT}/URBLYS_ranks_by_year.csv')
json.dump(R, open(f'{OUT}/URBLYS_revision_results.json', 'w'), indent=1, default=float)
print(json.dumps(R, indent=1, default=float))
