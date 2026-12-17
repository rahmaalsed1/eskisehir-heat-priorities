"""Step 5. Persistence of priority cells across summers, uncorrected exposure model, MODIS night-time tests.
Inputs : results/03_.../URBLYS_revision_cells.csv, results/02_.../cells_with_method_ranks.csv
Outputs: results/03_temporal_exposure_risk/URBLYS_revision_cells_full.csv, extra.json"""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import *
import pandas as pd, numpy as np, json
from scipy import stats
from scipy.spatial import cKDTree
d=pd.read_csv(R3/'URBLYS_revision_cells.csv'); p4=pd.read_csv(R2/'cells_with_method_ranks.csv')
d['method_robust']=p4.robust_all_methods.values
K=len(d); TOP=115; rng=np.random.default_rng(42); R={}
def tmm(X,w):
    N=(X-X.min(0))/(X.max(0)-X.min(0))*np.asarray(w); dp=np.sqrt(((N-N.max(0))**2).sum(1)); dm=np.sqrt(((N-N.min(0))**2).sum(1)); return dm/(dp+dm)
def top(s): return set(np.argsort(-s)[:TOP])
# --- point 2 extras
R['method_robust32_all7years']=int(((d.method_robust==1)&(d.top_decile_years==7)).sum())
R['method_robust32_ge5years']=int(((d.method_robust==1)&(d.top_decile_years>=5)).sum())
R['p09_34_all7']=int(((d.p_top10>=0.9)&(d.top_decile_years==7)).sum())
R['consensus82_ge5']=int(((d.p_top10>=0.6)&(d.top_decile_years>=5)).sum())
my=pd.read_csv(GEE/'URBLYS_cells_multiyear.csv'); L=my.pivot(index='cell_id',columns='year',values='LST_built').loc[d.cell_id]
R['LST_sd_across_years_mean_cell']=float(L.std(1).mean())
R['robust_minus_rest_LST_by_year']={int(y):round(float(L[y][d.method_robust.values==1].mean()-L[y][d.method_robust.values==0].mean()),2) for y in L.columns}
# --- point 1: risk model with log population density, min-max TOPSIS
d['log_pop']=np.log1p(d.pop_density)
crit=['LST','Vegetation_Deficit','log_pop']; X=d[crit].to_numpy(float)
sc={'Equal':[1/3]*3,'Hazard-led':[.5,.25,.25],'Vegetation-led':[.25,.5,.25],'Exposure-led':[.25,.25,.5]}
S={k:tmm(X,w) for k,w in sc.items()}; T={k:top(v) for k,v in S.items()}
cons=set.intersection(*T.values()); R['risk_consensus']=len(cons)
W=rng.dirichlet(np.ones(3),1000); cnt=np.zeros(K)
for w in W: cnt[list(top(tmm(X,w)))]+=1
d['p_top10_risk']=cnt/1000
R['risk_p09']=int((d.p_top10_risk>=0.9).sum()); R['risk_p05']=int((d.p_top10_risk>=0.5).sum())
haz=set(np.where(d.p_top10>=0.9)[0]); risk=set(np.where(d.p_top10_risk>=0.9)[0])
R['hazard34_and_risk_p09']=len(haz&risk)
R['method_robust32_and_risk_p09']=int(((d.method_robust==1)&(d.p_top10_risk>=0.9)).sum())
R['pop_in_hazard34']=float(d.pop_density[d.p_top10>=0.9].sum()*0.25); R['pop_in_risk_p09']=float(d.pop_density[d.p_top10_risk>=0.9].sum()*0.25)
R['popdens_median_hazard34']=float(d.pop_density[d.p_top10>=0.9].median()); R['popdens_median_risk']=float(d.pop_density[d.p_top10_risk>=0.9].median()); R['popdens_median_all']=float(d.pop_density.median())
R['LST_mean_risk_p09']=float(d.LST[d.p_top10_risk>=0.9].mean()); R['VD_mean_risk_p09']=float(d.Vegetation_Deficit[d.p_top10_risk>=0.9].mean())
R['bf_median_risk_p09']=float(d.built_fraction[d.p_top10_risk>=0.9].median())
ns=np.std((X-X.min(0))/(X.max(0)-X.min(0)),0); R['effective_share_minmax_logpop']=dict(zip(crit,(ns/ns.sum()).round(3).tolist()))
# bivariate hazard x exposure (terciles)
ht=pd.qcut(d.score_equal,3,labels=[1,2,3]).astype(int); et=pd.qcut(d.pop_density.rank(method='first'),3,labels=[1,2,3]).astype(int)
d['hazard_tercile']=ht; d['exposure_tercile']=et
R['high_high_cells']=int(((ht==3)&(et==3)).sum()); R['high_high_pop']=float(d.pop_density[(ht==3)&(et==3)].sum()*0.25)
R['high_hazard_low_exposure']=int(((ht==3)&(et==1)).sum())
# Gi* on risk equal score
xy=d[['center_x','center_y']].to_numpy(); Wm=np.zeros((K,K))
for a,b in cKDTree(xy).query_pairs(r=750): Wm[a,b]=Wm[b,a]=1
Ws=Wm+np.eye(K); x=S['Equal']; xb=x.mean(); s_=np.sqrt((x**2).mean()-xb**2); wi=Ws.sum(1)
d['GiZ_risk']=(Ws@x-xb*wi)/(s_*np.sqrt((K*(Ws**2).sum(1)-wi**2)/(K-1)))
R['risk_gi_hot95']=int((d.GiZ_risk>=1.96).sum()); R['risk_p09_in_hot95']=int(((d.p_top10_risk>=0.9)&(d.GiZ_risk>=1.96)).sum())
# locations of risk robust cells: components
r=d[d.p_top10_risk>=0.9].reset_index(drop=True); t=cKDTree(r[['center_x','center_y']]); par=list(range(len(r)))
def f(i):
    while par[i]!=i: i=par[i]
    return i
for a,b in t.query_pairs(750): par[f(a)]=f(b)
lab=pd.Series([f(i) for i in range(len(r))]); vc=lab.value_counts(); R['risk_clusters_sizes']=vc.tolist()[:6]
R['risk_cluster_centroids']=[r[lab==k][['lat','lon']].mean().round(3).tolist()+[int(n)] for k,n in vc.items()][:4]
# --- point 3: MODIS
ok=d.MODIS_day.notna()&d.MODIS_night.notna(); R['modis_n']=int(ok.sum())
R['landsat_vs_modis_day_r']=float(stats.pearsonr(d.LST[ok],d.MODIS_day[ok])[0]); R['landsat_vs_modis_night_r']=float(stats.pearsonr(d.LST[ok],d.MODIS_night[ok])[0])
R['landsat_vs_modis_night_rho']=float(stats.spearmanr(d.LST[ok],d.MODIS_night[ok])[0])
g1=d.MODIS_night[ok&(d.method_robust==1)]; g0=d.MODIS_night[ok&(d.method_robust==0)]
R['night_robust_mean']=float(g1.mean()); R['night_rest_mean']=float(g0.mean()); R['night_n_robust']=len(g1)
R['night_MWU_p']=float(stats.mannwhitneyu(g1,g0,alternative='greater').pvalue)
g1=d.MODIS_night[ok&(d.p_top10>=0.9)]; R['night_p09_mean_minus_rest']=float(g1.mean()-d.MODIS_night[ok&(d.p_top10<0.9)].mean()); R['night_p09_MWU_p']=float(stats.mannwhitneyu(g1,d.MODIS_night[ok&(d.p_top10<0.9)],alternative='greater').pvalue)
R['night_vs_builtfrac_rho']=float(stats.spearmanr(d.MODIS_night[ok],d.built_fraction[ok])[0])
R['night_vs_VD_rho']=float(stats.spearmanr(d.MODIS_night[ok],d.Vegetation_Deficit[ok])[0])
d.to_csv(CELLS_FULL,index=False)
json.dump(R,open(R3/'extra.json','w'),indent=1,default=float); print(json.dumps(R,indent=1,default=float))
