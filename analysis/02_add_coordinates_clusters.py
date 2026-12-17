"""Step 2. Add WGS84 lat/lon (UTM 36N inverse) to every cell and print cluster centroids.
Input/Output: results/01_hazard_topsis/URBLYS_Extended_Analysis_500m.csv (updated in place)"""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import *
import math, pandas as pd, numpy as np
def utm_inv(E,N,zone=36):
    a=6378137.0; f=1/298.257223563; e2=f*(2-f); k0=0.9996; ep2=e2/(1-e2)
    x=E-500000.0; y=N; M=y/k0; mu=M/(a*(1-e2/4-3*e2**2/64-5*e2**3/256))
    e1=(1-math.sqrt(1-e2))/(1+math.sqrt(1-e2))
    p1=mu+(3*e1/2-27*e1**3/32)*math.sin(2*mu)+(21*e1**2/16-55*e1**4/32)*math.sin(4*mu)+(151*e1**3/96)*math.sin(6*mu)
    C1=ep2*math.cos(p1)**2; T1=math.tan(p1)**2; N1=a/math.sqrt(1-e2*math.sin(p1)**2); R1=a*(1-e2)/(1-e2*math.sin(p1)**2)**1.5; D=x/(N1*k0)
    lat=p1-(N1*math.tan(p1)/R1)*(D**2/2-(5+3*T1+10*C1-4*C1**2-9*ep2)*D**4/24)
    lon=(D-(1+2*T1+C1)*D**3/6)/math.cos(p1)
    return math.degrees(lat), (zone-1)*6-180+3+math.degrees(lon)
c=pd.read_csv(DATA_ORIG/'consensus.csv'); cl8=pd.read_csv(DATA_ORIG/'cl8.csv')
m={}
for _,r in cl8.iterrows():
    for i in str(r.cell_ids).split(','): m[int(i)]=r.cluster_id
c['cl8']=c.cell_id.map(m)
g=c.groupby('cl8').agg(n=('cell_id','size'),x=('center_x','mean'),y=('center_y','mean'),bf=('built_fraction_valid','mean'),lst=('LST_built_mean_C','mean'),vd=('Vegetation_Deficit_all_valid_mean','mean'))
g[['lat','lon']]=[utm_inv(x,y) for x,y in zip(g.x,g.y)]
print(g.round(4).to_string())
d=pd.read_csv(BASE)
d[['lat','lon']]=[utm_inv(x,y) for x,y in zip(d.center_x,d.center_y)]
print('city centroid', d.lat.mean(), d.lon.mean())
print(d.sort_values('LST',ascending=False).head(8)[['cell_id','LST','Vegetation_Deficit','built_fraction','lat','lon']].round(4).to_string())
print(d.sort_values('LST').head(5)[['cell_id','LST','Vegetation_Deficit','built_fraction','lat','lon']].round(4).to_string())
d.to_csv(BASE,index=False)
