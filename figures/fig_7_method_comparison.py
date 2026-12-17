"""Figure 7: MCDA method comparison."""
from pathlib import Path
exec(open(Path(__file__).resolve().parent/'fig_1_2_5_6.py').read().split('# ---------- Figure 1')[0])
d=pd.read_csv(R2/'cells_with_method_ranks.csv'); res=pd.read_csv(R2/'mcda_method_comparison.csv')
k=115; tc=np.vstack([d[f'rank_TOPSIS_{s}'] for s in ['Equal','Thermal','Environmental']]).T<=k
tcons=tc.all(1); rob=d.robust_all_methods==1
fig=plt.figure(figsize=(7.4,3.6),constrained_layout=True); gs=fig.add_gridspec(1,2,width_ratios=[1,1.15])
ax=fig.add_subplot(gs[0]); scen=['Equal','Thermal','Environmental']; meths=['COPRAS','WSM','VIKOR']; cols={'COPRAS':'#5b8db8','WSM':'#e08a3c','VIKOR':'#7a5195'}
x=np.arange(3); bw=0.26
for i,m in enumerate(meths):
    v=[res[(res.scenario==s)&(res.method==m)].jaccard.item() for s in scen]
    ax.bar(x+(i-1)*bw,v,bw,color=cols[m],label=m)
    for xi,vi in zip(x+(i-1)*bw,v): ax.text(xi,vi+0.015,f'{vi:.2f}',ha='center',fontsize=6.3)
ax.set_xticks(x); ax.set_xticklabels(['Equal\n(0.5/0.5)','Thermal\n(0.7/0.3)','Environmental\n(0.3/0.7)'],fontsize=7.5)
ax.set_ylim(0,1.05); ax.set_ylabel('Jaccard index with TOPSIS top decile',fontsize=8)
ax.spines[['top','right']].set_visible(False); ax.legend(fontsize=7,frameon=False,loc='lower right',ncol=3,bbox_to_anchor=(1,1.0))
ax.set_title('(a) Top-decile overlap with TOPSIS',loc='left',fontsize=8.5,pad=16)
ax2=fig.add_subplot(gs[1])
colr=np.where(rob,'#b2182b',np.where(tcons,'#f4a582','#e6e6e6'))
P=[Polygon([(xx-250,yy-250),(xx+250,yy-250),(xx+250,yy+250),(xx-250,yy+250)]) for xx,yy in zip(d.center_x,d.center_y)]
ax2.add_collection(PatchCollection(P,facecolor=colr,edgecolor='white',linewidth=0.05))
districts(ax2,0.6); uext=(d.center_x.min()-3000,d.center_x.max()+3000,d.center_y.min()-3000,d.center_y.max()+3000); km_axes(ax2,uext)
scalebar(ax2,uext[1]-14000,uext[2]+2500,10000,'10 km'); north(ax2,uext[1]-4000,uext[3]-9000,3000)
ax2.legend(handles=[Patch(fc='#b2182b',label=f'Top decile in all 4 methods × 3 scenarios (n = {rob.sum()})'),Patch(fc='#f4a582',label=f'TOPSIS consensus only (n = {(tcons&~rob).sum()})'),Patch(fc='#e6e6e6',label='Other urban cells')],loc='lower left',fontsize=6.3,frameon=True,framealpha=0.9)
ax2.set_title('(b) Method-robust priority cells',loc='left',fontsize=8.5)
fig.savefig(OUT+'Fig7_method_comparison.png',dpi=300); print('ok')
