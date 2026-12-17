"""Figure 8: stability across seven summers."""
from pathlib import Path
exec(open(Path(__file__).resolve().parent/'fig_1_2_5_6.py').read().split('# ---------- Figure 1')[0])
import json
d=pd.read_csv(CELLS_FULL); R=json.load(open(R3/'URBLYS_revision_results.json'))
RK=pd.read_csv(R3/'URBLYS_ranks_by_year.csv',index_col=0)
yrs=[int(c) for c in RK.columns]; rho=[RK[str(y)].corr(RK['2026'],method='spearman') for y in yrs]
fig=plt.figure(figsize=(7.4,3.7),constrained_layout=True); gs=fig.add_gridspec(1,2,width_ratios=[1,1.15])
ax=fig.add_subplot(gs[0]); lm=[R['LST_mean_by_year'][str(y)] for y in yrs]
ax.bar(yrs,lm,color='#d6604d',width=0.6); ax.set_ylim(38,46); ax.set_ylabel('Mean built-surface LST of 1,149 cells (°C)',fontsize=8)
for y,v,n in zip(yrs,lm,[R['scenes_per_year'][str(y)] for y in yrs]): ax.text(y,38.25,f'{v:.1f}\nn={n}',ha='center',fontsize=6.2,color='white',weight='bold')
ax2=ax.twinx(); ax2.plot(yrs,[R['jaccard_2026_vs_each'][str(y)] for y in yrs],'o-',color='#2166ac',ms=3.5,lw=1,label='Jaccard (top decile) vs 2026')
ax2.plot(yrs,rho,'s--',color='#4d4d4d',ms=3,lw=0.8,label='Spearman ρ vs 2026'); ax2.set_ylim(0,1.15); ax2.set_ylabel('Agreement with 2026 ranking',fontsize=8)
ax2.legend(fontsize=6.3,loc='lower left',frameon=True,framealpha=.9); ax.spines['top'].set_visible(False); ax2.spines['top'].set_visible(False)
ax.set_xticks(yrs); ax.tick_params(axis='x',labelsize=7); ax.set_title('(a) Summer LST and ranking agreement, 2020–2026',loc='left',fontsize=8.5)
ax3=fig.add_subplot(gs[1]); f=d.top_decile_years.astype(int)
pal={0:'#eeeeee',1:'#fee5d9',2:'#fcbba1',3:'#fc9272',4:'#fb6a4a',5:'#ef3b2c',6:'#cb181d',7:'#67000d'}
P=[Polygon([(x-250,y-250),(x+250,y-250),(x+250,y+250),(x-250,y+250)]) for x,y in zip(d.center_x,d.center_y)]
ax3.add_collection(PatchCollection(P,facecolor=[pal[v] for v in f],edgecolor='white',linewidth=0.05))
districts(ax3,0.6); uext=(d.center_x.min()-3000,d.center_x.max()+3000,d.center_y.min()-3000,d.center_y.max()+3000); km_axes(ax3,uext)
scalebar(ax3,uext[1]-14000,uext[2]+2500,10000,'10 km'); north(ax3,uext[1]-4000,uext[3]-9000,3000)
h=[Patch(fc=pal[k],ec='#999',lw=.3,label=f'{k} of 7 summers (n = {(f==k).sum()})') for k in [7,6,5,4,3,2,1]]+[Patch(fc=pal[0],ec='#999',lw=.3,label='Never')]
ax3.legend(handles=h,loc='lower left',fontsize=5.8,frameon=True,framealpha=.9,title='Top decile (equal weights)',title_fontsize=6.2)
ax3.set_title('(b) Persistence of top-decile priority',loc='left',fontsize=8.5)
fig.savefig(OUT+'Fig8_multiyear_stability.png',dpi=300); print('ok')
