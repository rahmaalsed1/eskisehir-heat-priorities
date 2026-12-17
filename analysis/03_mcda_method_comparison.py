"""Step 3. Compare TOPSIS with WSM, VIKOR (v = 0.5) and COPRAS on the same matrix and weight scenarios.
Input : results/01_hazard_topsis/URBLYS_Extended_Analysis_500m.csv
Output: results/02_method_comparison/ (agreement table, ranks per method/scenario, summary json)"""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import *
import sys, json, numpy as np, pandas as pd
from scipy.stats import spearmanr, kendalltau

csv, crit, outdir = str(BASE), ['LST', 'Vegetation_Deficit'], str(R2)
d = pd.read_csv(csv)
X = d[crit].to_numpy(float)
m, n = X.shape

def topsis(X, w):
    V = X / np.sqrt((X**2).sum(0)) * w
    dp = np.sqrt(((V - V.max(0))**2).sum(1)); dm = np.sqrt(((V - V.min(0))**2).sum(1))
    return dm / (dp + dm)            # higher = higher priority

def wsm(X, w):
    N = (X - X.min(0)) / (X.max(0) - X.min(0))
    return (N * w).sum(1)

def vikor(X, w, v=0.5):
    f_best, f_worst = X.max(0), X.min(0)
    D = w * (f_best - X) / (f_best - f_worst)
    S, R = D.sum(1), D.max(1)
    Q = v*(S-S.min())/(S.max()-S.min()) + (1-v)*(R-R.min())/(R.max()-R.min())
    return -Q                         # lower Q = better -> negate so higher = priority

def copras(X, w):
    N = X / X.sum(0) * w
    return N.sum(1)                   # benefit-only: P_i (Q_i equals P_i without cost criteria)

methods = {'TOPSIS': topsis, 'WSM': wsm, 'VIKOR': vikor, 'COPRAS': copras}
if n == 2:
    scen = {'Equal': [0.5, 0.5], 'Thermal': [0.7, 0.3], 'Environmental': [0.3, 0.7]}
else:
    eq = [1/n]*n
    scen = {'Equal': eq}
    for j, c in enumerate(crit):           # one-criterion-emphasis scenarios (0.4 on c, rest shared)
        w = [0.6/(n-1)]*n; w[j] = 0.4; scen[f'{c}-led'] = w

k = int(round(0.10*m))
rows, ranks = [], {}
for sn, w in scen.items():
    w = np.array(w)
    sc = {mn: f(X, w) for mn, f in methods.items()}
    rk = {mn: pd.Series(-s).rank(method='min').to_numpy() for mn, s in sc.items()}
    top = {mn: set(np.argsort(-s)[:k]) for mn, s in sc.items()}
    for mn in methods:
        ranks[(sn, mn)] = rk[mn]
        if mn == 'TOPSIS': continue
        rho = spearmanr(rk['TOPSIS'], rk[mn])[0]; tau = kendalltau(rk['TOPSIS'], rk[mn])[0]
        inter = len(top['TOPSIS'] & top[mn]); jac = inter/len(top['TOPSIS'] | top[mn])
        rows.append(dict(scenario=sn, method=mn, spearman=rho, kendall=tau, shared_top=inter, jaccard=jac,
                         max_rank_shift=int(np.abs(rk['TOPSIS']-rk[mn]).max()),
                         median_rank_shift=float(np.median(np.abs(rk['TOPSIS']-rk[mn])))))
res = pd.DataFrame(rows)

# cross-method x cross-scenario consensus: cells in the top decile for every method and every scenario
allr = np.vstack(list(ranks.values()))
robust_all = (allr <= k).all(0)
# overlap with original TOPSIS-only consensus (if present)
out = {'n_cells': m, 'k_top': k, 'robust_all_methods_scenarios': int(robust_all.sum())}
if 'p_top10' in d:
    topsis_cons = np.vstack([ranks[(s, 'TOPSIS')] for s in scen]) <= k
    tc = topsis_cons.all(0)
    out['topsis_consensus'] = int(tc.sum())
    out['topsis_consensus_retained'] = int((tc & robust_all).sum())
d['robust_all_methods'] = robust_all.astype(int)
for (s, mn), r in ranks.items():
    d[f'rank_{mn}_{s}'] = r.astype(int)
res.to_csv(f'{outdir}/mcda_method_comparison.csv', index=False)
d.to_csv(f'{outdir}/cells_with_method_ranks.csv', index=False)
json.dump(out, open(f'{outdir}/mcda_summary.json', 'w'), indent=1)
pd.set_option('display.width', 200)
print(res.round(3).to_string(index=False)); print(out)
