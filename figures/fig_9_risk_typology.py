"""Figure 9: non-residential share and hazard/risk typology."""
from pathlib import Path
exec(open(Path(__file__).resolve().parent/'fig_1_2_5_6.py').read().split('# ---------- Figure 1')[0])
d=pd.read_csv(CELLS_FULL)
P=[Polygon([(x-250,y-250),(x+250,y-250),(x+250,y+250),(x-250,y+250)]) for x,y in zip(d.center_x,d.center_y)]
uext=(d.center_x.min()-3000,d.center_x.max()+3000,d.center_y.min()-3000,d.center_y.max()+3000)
fig,axs=plt.subplots(1,2,figsize=(7.4,3.9),constrained_layout=True)
# (a) residential correction
ax=axs[0]; v=d.nres_share
cl=np.where(v>0.5,'#6a51a3',np.where(v>0.2,'#bcbddc','#efedf5'))
ax.add_collection(PatchCollection(P,facecolor=cl,edgecolor='white',linewidth=0.05))
districts(ax,0.6); km_axes(ax,uext); scalebar(ax,uext[1]-14000,uext[2]+2500,10000,'10 km'); north(ax,uext[1]-4000,uext[3]-9000,3000)
ax.legend(handles=[Patch(fc='#6a51a3',label=f'> 0.5 (n = {(v>0.5).sum()})'),Patch(fc='#bcbddc',label=f'0.2–0.5 (n = {((v>0.2)&(v<=0.5)).sum()})'),Patch(fc='#efedf5',ec='#999',lw=.3,label=f'≤ 0.2 (n = {(v<=0.2).sum()})')],
          loc='lower left',fontsize=6.2,title='Non-residential share of\nbuilt surface (GHSL 2025)',title_fontsize=6.4,frameon=True,framealpha=.9)
ax.set_title('(a) Non-residential built surface',loc='left',fontsize=8.5)
# (b) typology
ax=axs[1]; col={'Hazard and risk priority':'#b2182b','Hazard priority only':'#6a51a3','Risk priority only':'#ef8a62','Other':'#eeeeee'}
pr=d.p_risk_res
c=[col[t] for t in d.typology]
c=[('#fddbc7' if (t=='Other' and p>=0.5) else cc) for t,p,cc in zip(d.typology,pr,c)]
ax.add_collection(PatchCollection(P,facecolor=c,edgecolor='white',linewidth=0.05))
districts(ax,0.6); km_axes(ax,uext); scalebar(ax,uext[1]-14000,uext[2]+2500,10000,'10 km')
n=d.typology.value_counts()
ax.legend(handles=[Patch(fc=col['Hazard and risk priority'],label=f"Hazard and risk priority (n = {n['Hazard and risk priority']})"),
 Patch(fc=col['Hazard priority only'],label=f"Hazard priority only (n = {n['Hazard priority only']})"),
 Patch(fc=col['Risk priority only'],label=f"Risk priority only (n = {n['Risk priority only']})"),
 Patch(fc='#fddbc7',label=f"Conditional risk priority, 0.5 ≤ P < 0.9 (n = {((d.typology=='Other')&(pr>=0.5)).sum()})"),
 Patch(fc='#eeeeee',ec='#999',lw=.3,label='Other urban cells')],loc='lower left',fontsize=5.9,frameon=True,framealpha=.92)
ax.set_title('(b) Hazard and risk priorities (P ≥ 0.9)',loc='left',fontsize=8.5)
fig.savefig(OUT+'Fig9_risk_typology.png',dpi=300); print('ok')
