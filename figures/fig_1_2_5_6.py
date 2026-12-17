"""Figures 1 (study area), 2 (workflow), 5 (LST-VD scatter), 6 (priority maps). Also the shared map helpers."""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis"))
from paths import *
import csv, json, math, sqlite3, struct, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Patch, FancyBboxPatch
from matplotlib.collections import PatchCollection
from matplotlib.lines import Line2D
csv.field_size_limit(10**9)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.linewidth':0.6})
OUT=str(FIGS)+'/'
def fwd(lat,lon,zone=36):
    a=6378137.0; f=1/298.257223563; e2=f*(2-f); ep2=e2/(1-e2); k0=0.9996
    lon0=math.radians((zone-1)*6-180+3); p=math.radians(lat); l=math.radians(lon)
    N=a/math.sqrt(1-e2*math.sin(p)**2); T=math.tan(p)**2; C=ep2*math.cos(p)**2; A=math.cos(p)*(l-lon0)
    M=a*((1-e2/4-3*e2**2/64-5*e2**3/256)*p-(3*e2/8+3*e2**2/32+45*e2**3/1024)*math.sin(2*p)+(15*e2**2/256+45*e2**3/1024)*math.sin(4*p)-(35*e2**3/3072)*math.sin(6*p))
    x=k0*N*(A+(1-T+C)*A**3/6+(5-18*T+T*T+72*C-58*ep2)*A**5/120)+500000
    y=k0*(M+N*math.tan(p)*(A*A/2+(5-T+9*C+4*C*C)*A**4/24+(61-58*T+T*T+600*C-330*ep2)*A**6/720))
    return x,y
dist={}
for r in csv.DictReader(open(DATA_ORIG/'districts.csv')):
    ring=json.loads(r['.geo'])['coordinates'][0]; dist[r['ilce_adi']]=np.array([fwd(la,lo) for lo,la in ring])
c=sqlite3.connect(GIS/'URBLYS_Results_500m.gpkg')
df=pd.read_sql('select * from topsis_equal_scores',c)
def cells(ax,colors,lw=0.08,ec='white'):
    P=[Polygon([(x-250,y-250),(x+250,y-250),(x+250,y+250),(x-250,y+250)]) for x,y in zip(df.center_x,df.center_y)]
    ax.add_collection(PatchCollection(P,facecolor=colors,edgecolor=ec,linewidth=lw))
def districts(ax,lw=0.7,labels=False):
    for n,xy in dist.items():
        ax.plot(xy[:,0],xy[:,1],color='#444444',lw=lw)
    if labels:
        ax.text(*dist['Tepebaşı'].mean(0)+[0,9000],'TEPEBAŞI',ha='center',fontsize=9,color='#333',weight='bold')
        ax.text(*dist['Odunpazarı'].mean(0)+[0,-6000],'ODUNPAZARI',ha='center',fontsize=9,color='#333',weight='bold')
def km_axes(ax,ext=None):
    ax.set_aspect('equal')
    if ext: ax.set_xlim(ext[0],ext[1]); ax.set_ylim(ext[2],ext[3])
    ax.set_xticks([]); ax.set_yticks([])
def scalebar(ax,x0,y0,L=10000,label='10 km'):
    ax.plot([x0,x0+L],[y0,y0],color='k',lw=2.2,solid_capstyle='butt'); ax.plot([x0,x0+L/2],[y0,y0],color='white',lw=1.0,solid_capstyle='butt')
    ax.text(x0+L/2,y0+1100,label,ha='center',fontsize=8)
def north(ax,x,y,s=3500):
    ax.annotate('',xy=(x,y+s),xytext=(x,y),arrowprops=dict(arrowstyle='-|>',color='k',lw=1.2))
    ax.text(x,y+s+700,'N',ha='center',fontsize=9,weight='bold')
allxy=np.vstack(list(dist.values()))
# ---------- Figure 1
fig,ax=plt.subplots(figsize=(7.2,6.2))
cells(ax,['#c0392b' if b>=0.5 else '#e59866' for b in df.built_fraction],lw=0.05)
districts(ax,1.0,True)
pad=3000; ext=(allxy[:,0].min()-pad,allxy[:,0].max()+pad,allxy[:,1].min()-pad,allxy[:,1].max()+pad)
km_axes(ax,ext)
scalebar(ax,ext[0]+4000,ext[2]+4000,20000,'20 km'); north(ax,ext[1]-6000,ext[3]-10000)
for lat in [39.6,39.8,40.0]:
    xs=[fwd(lat,lo) for lo in np.linspace(30.1,31.1,30)]; ax.plot(*zip(*xs),color='#bbbbbb',lw=0.4,ls=':',zorder=0)
    ax.text(ext[0]+300,fwd(lat,30.2)[1],f'{lat:.1f}°N',fontsize=7,color='#777',va='bottom')
for lon in [30.2,30.4,30.6,30.8,31.0]:
    ys=[fwd(la,lon) for la in np.linspace(39.3,40.2,30)]; ax.plot(*zip(*ys),color='#bbbbbb',lw=0.4,ls=':',zorder=0)
    ax.text(fwd(39.42,lon)[0],ext[2]+300,f'{lon:.1f}°E',fontsize=7,color='#777',ha='center')
ax.legend(handles=[Line2D([0],[0],color='#444',lw=1,label='District boundary'),Patch(fc='#c0392b',ec='w',label='Urban cell, built-up fraction ≥ 0.5'),Patch(fc='#e59866',ec='w',label='Urban cell, built-up fraction 0.1–0.5')],loc='lower right',fontsize=7.5,frameon=True,framealpha=0.9)
fig.savefig(OUT+'Fig1_study_area.png',dpi=300,bbox_inches='tight'); plt.close()
# ---------- Figure 2 workflow
fig,ax=plt.subplots(figsize=(7.2,7.6)); ax.set_xlim(0,10); ax.set_ylim(0,13); ax.axis('off')
def box(x,y,w,h,t,fc):
    ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=0.08,rounding_size=0.15',fc=fc,ec='#555',lw=0.7)); ax.text(x+w/2,y+h/2,t,ha='center',va='center',fontsize=8)
def arr(x1,y1,x2,y2): ax.annotate('',xy=(x2,y2),xytext=(x1,y1),arrowprops=dict(arrowstyle='-|>',color='#555',lw=0.9))
C1,C2,C3,C4='#dbe9f6','#e3f1e0','#fdebd0','#f5d5d5'
ax.text(0.1,12.7,'1  Indicators',fontsize=8.5,weight='bold',bbox=dict(fc='white',ec='none',pad=1.5),zorder=5); 
box(0.2,11.2,4.4,1.2,'Landsat 8/9 C2 L2, 48 scenes\nJun–Aug 2026 → QA_PIXEL mask\n(bits 0–5), per-pixel median',C1)
box(5.4,11.2,4.4,1.2,'Dynamic World V1, 267 obs.\nmean built-up probability',C1)
box(0.2,9.5,2.1,1.1,'LST (°C)\nST_B10, 30 m',C1); box(2.5,9.5,2.1,1.1,'NDVI → vegetation\ndeficit (VD)',C1)
box(5.4,9.5,4.4,1.1,'Urban mask\nbuilt-up probability ≥ 0.40',C1)
arr(1.25,11.2,1.25,10.6); arr(3.55,11.2,3.55,10.6); arr(7.6,11.2,7.6,10.6)
ax.text(0.1,8.95,'2  Spatial alternatives',fontsize=8.5,weight='bold',bbox=dict(fc='white',ec='none',pad=1.5),zorder=5)
box(1.5,7.4,7,1.2,'500 m grid; keep cells with full valid coverage and built-up fraction ≥ 0.10\n→ 1,149 alternatives; LST averaged over built-up pixels, VD over all pixels',C2)
arr(1.25,9.5,3,8.6); arr(3.55,9.5,4.3,8.6); arr(7.6,9.5,7,8.6)
ax.text(0.1,6.85,'3  Ranking',fontsize=8.5,weight='bold',bbox=dict(fc='white',ec='none',pad=1.5),zorder=5)
box(1.5,5.4,7,1.1,'TOPSIS: vector normalisation, weights, distances to ideal\nand negative-ideal solutions → closeness C$_i$ and rank',C3)
arr(5,7.4,5,6.5)
ax.text(0.1,4.85,'4  Robustness and spatial analysis',fontsize=8.5,weight='bold',bbox=dict(fc='white',ec='none',pad=1.5),zorder=5)
box(0.2,3.0,3.0,1.5,'3 scenarios\n(50/50, 70/30, 30/70)\nρ, τ, Jaccard,\nrank range',C4)
box(3.5,3.0,3.0,1.5,'Monte Carlo\n1,000 draws\nw$_{LST}$ ~ U(0.05, 0.95)\n→ P(top 10%)',C4)
box(6.8,3.0,3.0,1.5,"Moran's I\nGetis–Ord Gi*\n(queen contiguity,\n499 permutations)",C4)
arr(3.5,5.4,1.7,4.5); arr(5,5.4,5,4.5); arr(6.5,5.4,8.3,4.5)
ax.text(0.1,2.45,'5  Output',fontsize=8.5,weight='bold',bbox=dict(fc='white',ec='none',pad=1.5),zorder=5)
box(1.5,0.8,7,1.2,'Consensus cells (82), robust priorities (34), hot-spot clusters\n→ intervention zones matched to urban type',C2)
arr(1.7,3.0,3.5,2.0); arr(5,3.0,5,2.0); arr(8.3,3.0,6.5,2.0)
fig.savefig(OUT+'Fig2_workflow.png',dpi=300,bbox_inches='tight'); plt.close()
# ---------- Figure 5 scatter
cons=df.consensus==1
fig,ax=plt.subplots(figsize=(6.2,4.6))
s=ax.scatter(df.LST_built_C,df.Veg_Deficit,c=df.built_fraction,cmap='viridis',s=10,lw=0)
ax.scatter(df.LST_built_C[cons],df.Veg_Deficit[cons],facecolors='none',edgecolors='#d7301f',s=26,lw=0.8,label='Consensus cells (n = 82)')
b=np.polyfit(df.LST_built_C,df.Veg_Deficit,1); xx=np.linspace(df.LST_built_C.min(),df.LST_built_C.max(),10)
ax.plot(xx,np.polyval(b,xx),color='k',lw=0.9,ls='--',label='OLS fit (r = 0.58)')
ax.set_xlabel('Built-surface LST (°C)'); ax.set_ylabel('Vegetation deficit (cell mean, 0–1)')
ax.legend(loc='lower right',frameon=False,fontsize=8); fig.colorbar(s,ax=ax,label='Built-up fraction')
ax.spines[['top','right']].set_visible(False)
fig.savefig(OUT+'Fig5_LST_VD_scatter.png',dpi=300,bbox_inches='tight'); plt.close()
# ---------- Figure 6
import re
fig,axs=plt.subplots(2,2,figsize=(7.4,6.6),constrained_layout=True)
uext=(df.center_x.min()-3000,df.center_x.max()+3000,df.center_y.min()-3000,df.center_y.max()+3000)
T=[('topsis_equal_scores','(a) TOPSIS closeness, equal weights'),('monte_carlo_robustness','(b) Monte Carlo robustness'),('gi_hotspots','(c) Getis–Ord Gi* hot and cold spots'),('consensus_cells','(d) Consensus top-decile cells')]
for ax,(t,title) in zip(axs.flat,T):
    qml=c.execute('select styleQML from layer_styles where f_table_name=?',(t,)).fetchone()[0]
    field=re.search(r'attr="([^"]+)"',qml).group(1); cats=re.findall(r'value="([^"]+)" label="([^"]+)"',qml)
    cols=[tuple(int(x)/255 for x in m.split(',')[:3]) for m in re.findall(r'name="color" type="QString" value="([^"]+)"',qml)]
    cmap={v:col for (v,_),col in zip(cats,cols)}; d2=pd.read_sql(f'select {field} from "{t}"',c)
    cells(ax,[cmap[v] for v in d2[field]],lw=0.05)
    districts(ax,0.6); km_axes(ax,uext); ax.set_title(title,loc='left',fontsize=8.5)
    ax.legend(handles=[Patch(fc=col,ec='#999',lw=0.3,label=lab) for (v,lab),col in zip(cats,cols)],loc='lower left',fontsize=6.3,frameon=True,framealpha=0.85,borderpad=0.3,handlelength=1.2)
    scalebar(ax,uext[1]-14000,uext[2]+2500,10000,'10 km')
north(axs[0,0],uext[1]-4000,uext[3]-9000,3000)
fig.savefig(OUT+'Fig6_priority_maps.png',dpi=300); plt.close()
print('ok')
