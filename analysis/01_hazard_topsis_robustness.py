"""Step 1. Reproduce the URBLYS TOPSIS run and add robustness statistics.
Inputs : data/original_pipeline/*.csv (decision matrix, final alternatives, weight scenarios, consensus)
Outputs: results/01_hazard_topsis/URBLYS_Extended_Analysis_500m.csv
Adds   : verification of TOPSIS scores, scenario rank correlations, Monte Carlo P(top 10%)
         (1,000 draws, w_LST ~ U(0.05, 0.95), seed 42), Moran's I and Getis-Ord Gi* (queen, 750 m)."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import *
import sys, numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0,str(SRC))
from mcdm_engine import MCDMEngine
from weighting_engine import WeightingEngine
D=str(DATA_ORIG)+'/'
fa=pd.read_csv(D+'final_alts.csv'); dm=pd.read_csv(D+'decision_matrix.csv'); ws=pd.read_csv(D+'weight_sens.csv'); cons=pd.read_csv(D+'consensus.csv')
print('N', len(fa), len(dm), len(ws), len(cons))
X=dm[['LST','Vegetation_Deficit']].values
print(dm[['LST','Vegetation_Deficit']].describe().round(4))
# correlations
r,p=stats.pearsonr(X[:,0],X[:,1]); rs,ps=stats.spearmanr(X[:,0],X[:,1])
print(f'LST vs VD: pearson {r:.4f} p={p:.2e}; spearman {rs:.4f} p={ps:.2e}')
NDVI_proxy = None
bf=fa.set_index('cell_id').loc[dm.cell_id,'built_fraction_valid'].values
for name,v in [('LST',X[:,0]),('VD',X[:,1])]:
    print(name,'vs built_fraction spearman', round(stats.spearmanr(v,bf)[0],4))
print('CV LST',X[:,0].std()/X[:,0].mean(),'CV VD',X[:,1].std()/X[:,1].mean())
# verify TOPSIS
sc={}
for nm,w in [('Equal_50_50',[.5,.5]),('Thermal_70_30',[.7,.3]),('Environmental_30_70',[.3,.7])]:
    res=MCDMEngine.topsis(X,w,['benefit','benefit'],list(dm.cell_id)).set_index('Alternative')
    m=ws.set_index('cell_id')
    d=np.abs(res.loc[m.index,'TOPSIS_Score'].values-m[nm+'_score'].values).max()
    rk=(res.loc[m.index,'Rank'].values==m[nm+'_rank'].values).mean()
    print(nm,'max score diff',d,'rank match',rk)
    sc[nm]=res.loc[dm.cell_id,'TOPSIS_Score'].values
# entropy
print('entropy', WeightingEngine.entropy_weights(X)['weights'])
# score vs built fraction
for k,v in sc.items(): print(k,'score~built_frac spearman',round(stats.spearmanr(v,bf)[0],3))
# top 10% composition by built fraction
top=np.argsort(-sc['Equal_50_50'])[:115]
print('built frac all median',np.median(bf),' top10 median',np.median(bf[top]), ' top10 share bf<0.25', (bf[top]<0.25).mean(), ' all share', (bf<0.25).mean())
print('consensus built frac describe'); print(cons.built_fraction_valid.describe().round(3))
print('consensus bf<0.25 share',(cons.built_fraction_valid<0.25).mean())
# Monte Carlo weights
rng=np.random.default_rng(42); n=1000; K=len(dm); topcount=np.zeros(K); ranks=np.zeros((n,K))
wl=rng.uniform(0.05,0.95,n)
for i,w in enumerate(wl):
    s=MCDMEngine.topsis(X,[w,1-w],['benefit','benefit'],list(range(K))).sort_values('Alternative')['TOPSIS_Score'].values
    rk=stats.rankdata(-s,method='min'); ranks[i]=rk; topcount+= rk<=115
prob=topcount/n
dm['p_top10']=prob; dm['rank_median']=np.median(ranks,0); dm['rank_iqr']=np.percentile(ranks,75,0)-np.percentile(ranks,25,0)
dm['score_equal']=sc['Equal_50_50']; dm['built_fraction']=bf
print('MC: cells p>=0.9',(prob>=0.9).sum(),' p>=0.5',(prob>=0.5).sum(), ' p>0', (prob>0).sum())
cid=set(cons.cell_id); print('consensus with p>=0.9', sum(prob[dm.cell_id.isin(cid)]>=0.9), 'of', len(cid))
print('consensus p describe', pd.Series(prob[dm.cell_id.isin(cid).values]).describe().round(3).to_dict())
# Moran's I and Gi* on grid (queen, 500m)
xy=dm[['center_x','center_y']].values
from scipy.spatial import cKDTree
t=cKDTree(xy); pairs=t.query_pairs(r=500*1.5)
W=np.zeros((K,K))
for a,b in pairs: W[a,b]=W[b,a]=1
def moran(z):
    z=z-z.mean(); S0=W.sum(); return K/S0*(z@W@z)/(z@z)
def moran_perm(v,nperm=999):
    I=moran(v); sims=np.array([moran(rng.permutation(v)) for _ in range(nperm)])
    return I,(np.sum(sims>=I)+1)/(nperm+1)
for nm,v in [('LST',X[:,0]),('VD',X[:,1]),('Score_equal',sc['Equal_50_50'])]:
    I,p=moran_perm(v,499); print(f"Moran I {nm}: {I:.4f} p={p:.3f}")
# Gi*
Ws=W+np.eye(K); x=sc['Equal_50_50']; xb=x.mean(); s=np.sqrt((x**2).mean()-xb**2)
wi=Ws.sum(1); num=Ws@x-xb*wi; den=s*np.sqrt((K*(Ws**2).sum(1)-wi**2)/(K-1)); gz=num/den
dm['GiZ']=gz
print('Gi* hot spots z>=2.58:',(gz>=2.58).sum(),' z>=1.96:',(gz>=1.96).sum(),' cold z<=-1.96',(gz<=-1.96).sum())
print('consensus cells in Gi* 95% hotspot', dm[dm.cell_id.isin(cid)].GiZ.ge(1.96).sum())
print('isolated consensus (no queen neighbour in consensus)')
# lat lon
try:
    from pyproj import Transformer
    T=Transformer.from_crs(32636,4326,always_xy=True); lon,lat=T.transform(dm.center_x.values,dm.center_y.values); dm['lon']=lon; dm['lat']=lat
except Exception as e: print('no pyproj',e)
dm.to_csv(BASE,index=False)
