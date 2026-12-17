"""Step 7. Heat-risk model: LST + vegetation deficit + log residential density (GHSL corrected by nres_share),
min-max TOPSIS, 4 weight scenarios, 1,000 Dirichlet weight draws, Gi*, hazard/risk typology.
Input/Output: results/03_temporal_exposure_risk/URBLYS_revision_cells_full.csv, risk.json"""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import *
import pandas as pd, numpy as np, json
from scipy import stats
from scipy.spatial import cKDTree
d=pd.read_csv(CELLS_FULL); K=len(d); TOP=115; R={}
def tmm(X,w):
    N=(X-X.min(0))/(X.max(0)-X.min(0))*np.asarray(w); dp=np.sqrt(((N-N.max(0))**2).sum(1)); dm=np.sqrt(((N-N.min(0))**2).sum(1)); return dm/(dp+dm)
def tvec(X,w):
    V=X/np.sqrt((X**2).sum(0))*np.asarray(w); dp=np.sqrt(((V-V.max(0))**2).sum(1)); dm=np.sqrt(((V-V.min(0))**2).sum(1)); return dm/(dp+dm)
def top(s): return set(np.argsort(-s)[:TOP])
d['pop_res_density']=d.pop_density*(1-d.nres_share)          # residential correction
d['pop_res_density_strict']=np.where(d.nres_share>0.5,0,d.pop_res_density)
R['pop_total_raw']=float(d.pop_density.sum()*0.25); R['pop_total_res']=float(d.pop_res_density.sum()*0.25)
osb=d.nres_share>0.5; R['n_nres_gt05']=int(osb.sum()); R['pop_raw_in_nres_cells']=float(d.pop_density[osb].sum()*0.25); R['pop_res_in_nres_cells']=float(d.pop_res_density[osb].sum()*0.25)
scen={'Equal':[1/3]*3,'Hazard-led':[.5,.25,.25],'Vegetation-led':[.25,.5,.25],'Exposure-led':[.25,.25,.5]}
out={}
for tag,col in [('res','pop_res_density'),('strict','pop_res_density_strict'),('raw','pop_density')]:
    X=np.c_[d.LST,d.Vegetation_Deficit,np.log1p(d[col])]
    rng=np.random.default_rng(42); cnt=np.zeros(K)
    for w in rng.dirichlet(np.ones(3),1000): cnt[list(top(tmm(X,w)))]+=1
    p=cnt/1000; d[f'p_risk_{tag}']=p
    S={k:tmm(X,w) for k,w in scen.items()}; cons=set.intersection(*[top(v) for v in S.values()])
    d[f'risk_score_{tag}']=S['Equal']
    out[tag]=dict(p09=int((p>=.9).sum()),p05=int((p>=.5).sum()),consensus=len(cons),
                  p09_in_osb=int(((p>=.9)&osb).sum()),pop_in_p09=float(d[col][p>=.9].sum()*0.25),
                  hazard34_overlap=int(((p>=.9)&(d.p_top10>=.9)).sum()),
                  method32_overlap=int(((p>=.9)&(d.method_robust==1)).sum()))
    if tag=='res':
        Xv=X; R['vector_vs_minmax_jaccard_equal']=len(top(tvec(X,[1/3]*3))&top(S['Equal']))/len(top(tvec(X,[1/3]*3))|top(S['Equal']))
        ns=np.std((X-X.min(0))/(X.max(0)-X.min(0)),0); R['eff_share_minmax']=dict(zip(['LST','VD','log_pop_res'],(ns/ns.sum()).round(3).tolist()))
        vs=np.std(X/np.sqrt((X**2).sum(0)),0); R['eff_share_vector']=dict(zip(['LST','VD','log_pop_res'],(vs/vs.sum()).round(3).tolist()))
        R['jaccard_scen_vs_equal']={k:round(len(top(v)&top(S['Equal']))/len(top(v)|top(S['Equal'])),3) for k,v in S.items()}
        R['jaccard_risk_vs_hazard_equal']=len(top(S['Equal'])&top(d.score_equal.to_numpy()))/len(top(S['Equal'])|top(d.score_equal.to_numpy()))
R['models']=out
r=d.p_risk_res>=0.9; sel=d[r]
R['risk_p09_LST_mean']=float(sel.LST.mean()); R['risk_p09_VD_mean']=float(sel.Vegetation_Deficit.mean()); R['risk_p09_popres_median']=float(sel.pop_res_density.median())
R['risk_p09_bf_median']=float(sel.built_fraction.median()); R['risk_p09_nres_max']=float(sel.nres_share.max())
R['risk_p09_years_top_ge5']=int((sel.top_decile_years>=5).sum())
R['risk_p09_night_minus_rest']=float(d.MODIS_night[r].mean()-d.MODIS_night[~r].mean())
R['popres_median_all']=float(d.pop_res_density.median())
# Gi*
xy=d[['center_x','center_y']].to_numpy(); Wm=np.zeros((K,K))
for a,b in cKDTree(xy).query_pairs(r=750): Wm[a,b]=Wm[b,a]=1
Ws=Wm+np.eye(K); x=d.risk_score_res.to_numpy(); xb=x.mean(); s_=np.sqrt((x**2).mean()-xb**2); wi=Ws.sum(1)
d['GiZ_risk']=(Ws@x-xb*wi)/(s_*np.sqrt((K*(Ws**2).sum(1)-wi**2)/(K-1)))
R['risk_gi_hot95']=int((d.GiZ_risk>=1.96).sum()); R['risk_p09_in_hot95']=int((r&(d.GiZ_risk>=1.96)).sum())
# clusters of risk-robust cells
rr=d[r].reset_index(drop=True); t=cKDTree(rr[['center_x','center_y']]); par=list(range(len(rr)))
def f(i):
    while par[i]!=i: i=par[i]
    return i
for a,b in t.query_pairs(750): par[f(a)]=f(b)
lab=pd.Series([f(i) for i in range(len(rr))]); vc=lab.value_counts()
R['risk_clusters']=[dict(n=int(n),lat=round(rr[lab==k].lat.mean(),3),lon=round(rr[lab==k].lon.mean(),3),pop=round(float(rr[lab==k].pop_res_density.sum()*0.25)),LST=round(float(rr[lab==k].LST.mean()),1)) for k,n in vc.items()]
# typology: hazard robust (p>=0.9) x risk robust
d['typology']=np.select([(d.p_top10>=.9)&r,(d.p_top10>=.9)&~r,~(d.p_top10>=.9)&r],['Hazard and risk priority','Hazard priority only','Risk priority only'],'Other')
R['typology_counts']=d.typology.value_counts().to_dict()
R['typology_pop']={k:round(float(d.pop_res_density[d.typology==k].sum()*0.25)) for k in d.typology.unique()}
R['typology_nres_median']={k:round(float(d.nres_share[d.typology==k].median()),2) for k in d.typology.unique()}
d.to_csv(CELLS_FULL,index=False)
json.dump(R,open(R3/'risk.json','w'),indent=1,default=float); print(json.dumps(R,indent=1,default=float))
