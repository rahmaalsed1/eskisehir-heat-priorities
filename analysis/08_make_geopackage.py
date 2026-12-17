"""Step 8. Write the styled 500 m GeoPackage (EPSG:32636) for QGIS: TOPSIS scores, Monte Carlo
robustness, Gi* hot spots, consensus cells. Output: results/gis/URBLYS_Results_500m.gpkg"""
import sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent))
from paths import *
import sqlite3, struct, os, numpy as np, pandas as pd, datetime
D=str(DATA_ORIG)+'/'; O=str(GIS/'URBLYS_Results_500m.gpkg')
if os.path.exists(O): os.remove(O)
d=pd.read_csv(BASE)
fa=pd.read_csv(D+'final_alts.csv').set_index('cell_id'); ws=pd.read_csv(D+'weight_sens.csv').set_index('cell_id')
cons=set(pd.read_csv(D+'consensus.csv').cell_id); cl8=pd.read_csv(D+'cl8.csv')
m={}
for _,r in cl8.iterrows():
    for i in str(r.cell_ids).split(','): m[int(i)]=int(r.cluster_id)
d=d.set_index('cell_id')
df=pd.DataFrame({'cell_id':d.index,'center_x':d.center_x,'center_y':d.center_y,'lat':d.lat.round(6),'lon':d.lon.round(6),
 'built_fraction':fa.loc[d.index,'built_fraction_valid'].round(4).values,'built_area_ha':fa.loc[d.index,'built_area_ha'].round(2).values,
 'LST_built_C':d.LST.round(3),'Veg_Deficit':d.Vegetation_Deficit.round(4)})
for s in ['Equal_50_50','Thermal_70_30','Environmental_30_70']:
    df['score_'+s]=ws.loc[d.index,s+'_score'].round(5).values; df['rank_'+s]=ws.loc[d.index,s+'_rank'].values
r3=df[['rank_Equal_50_50','rank_Thermal_70_30','rank_Environmental_30_70']]
df['rank_range']=(r3.max(1)-r3.min(1)).values
df['MC_p_top10']=d.p_top10.round(3); df['MC_rank_median']=d.rank_median; df['MC_rank_IQR']=d.rank_iqr
df['GiZ']=d.GiZ.round(3)
df['consensus']=df.cell_id.isin(cons).astype(int); df['cluster_8n']=df.cell_id.map(m).fillna(0).astype(int)
def q5(v):
    qs=np.quantile(v,[.2,.4,.6,.8]); return np.digitize(v,qs)
df['topsis_class']=pd.Categorical.from_codes(q5(df.score_Equal_50_50),['1 Very low','2 Low','3 Moderate','4 High','5 Very high']).astype(str)
def mc(p): return '1 Robust priority (p ≥ 0.9)' if p>=.9 else '2 Conditional priority (0.5 ≤ p < 0.9)' if p>=.5 else '3 Marginal (0 < p < 0.5)' if p>0 else '4 Never in top 10%'
df['MC_class']=df.MC_p_top10.map(mc)
def gi(z): return ('1 Hot spot 99%' if z>=2.576 else '2 Hot spot 95%' if z>=1.96 else '3 Hot spot 90%' if z>=1.645 else
                   '7 Cold spot 99%' if z<=-2.576 else '6 Cold spot 95%' if z<=-1.96 else '5 Cold spot 90%' if z<=-1.645 else '4 Not significant')
df['Gi_class']=df.GiZ.map(gi)
df['consensus_class']=np.where(df.consensus==1,'Consensus top 10% (n = 82)','Other urban cells')
qb=np.quantile(df.score_Equal_50_50,[0,.2,.4,.6,.8,1]).round(3)
print('TOPSIS quintile breaks',qb); print(df.MC_class.value_counts()); print(df.Gi_class.value_counts().sort_index())
WKT='PROJCS["WGS 84 / UTM zone 36N",GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563,AUTHORITY["EPSG","7030"]],AUTHORITY["EPSG","6326"]],PRIMEM["Greenwich",0,AUTHORITY["EPSG","8901"]],UNIT["degree",0.0174532925199433,AUTHORITY["EPSG","9122"]],AUTHORITY["EPSG","4326"]],PROJECTION["Transverse_Mercator"],PARAMETER["latitude_of_origin",0],PARAMETER["central_meridian",33],PARAMETER["scale_factor",0.9996],PARAMETER["false_easting",500000],PARAMETER["false_northing",0],UNIT["metre",1,AUTHORITY["EPSG","9001"]],AXIS["Easting",EAST],AXIS["Northing",NORTH],AUTHORITY["EPSG","32636"]]'
con=sqlite3.connect(O); c=con.cursor()
c.execute('PRAGMA application_id=1196444487'); c.execute('PRAGMA user_version=10300')
c.executescript('''
CREATE TABLE gpkg_spatial_ref_sys (srs_name TEXT NOT NULL, srs_id INTEGER NOT NULL PRIMARY KEY, organization TEXT NOT NULL, organization_coordsys_id INTEGER NOT NULL, definition TEXT NOT NULL, description TEXT);
CREATE TABLE gpkg_contents (table_name TEXT NOT NULL PRIMARY KEY, data_type TEXT NOT NULL, identifier TEXT UNIQUE, description TEXT DEFAULT '', last_change DATETIME NOT NULL DEFAULT (strftime('%Y-%m-%dT%H:%M:%fZ','now')), min_x DOUBLE, min_y DOUBLE, max_x DOUBLE, max_y DOUBLE, srs_id INTEGER);
CREATE TABLE gpkg_geometry_columns (table_name TEXT NOT NULL, column_name TEXT NOT NULL, geometry_type_name TEXT NOT NULL, srs_id INTEGER NOT NULL, z TINYINT NOT NULL, m TINYINT NOT NULL, CONSTRAINT pk_geom_cols PRIMARY KEY (table_name, column_name));
''')
c.executemany('INSERT INTO gpkg_spatial_ref_sys VALUES (?,?,?,?,?,?)',[
 ('Undefined cartesian SRS',-1,'NONE',-1,'undefined',None),('Undefined geographic SRS',0,'NONE',0,'undefined',None),
 ('WGS 84 geodetic',4326,'EPSG',4326,'GEOGCS["WGS 84",DATUM["WGS_1984",SPHEROID["WGS 84",6378137,298.257223563]],PRIMEM["Greenwich",0],UNIT["degree",0.0174532925199433],AUTHORITY["EPSG","4326"]]',None),
 ('WGS 84 / UTM zone 36N',32636,'EPSG',32636,WKT,None)])
def geom(x,y,h=250.0):
    xs=[x-h,x+h,x+h,x-h,x-h]; ys=[y-h,y-h,y+h,y+h,y-h]
    wkb=struct.pack('<BIII',1,3,1,5)+b''.join(struct.pack('<dd',a,b) for a,b in zip(xs,ys))
    return b'GP'+struct.pack('<BBi',0,3,32636)+struct.pack('<dddd',x-h,x+h,y-h,y+h)+wkb
cols=[c_ for c_ in df.columns]
def sqltype(s): return 'INTEGER' if pd.api.types.is_integer_dtype(s) else 'REAL' if pd.api.types.is_float_dtype(s) else 'TEXT'
ext=(df.center_x.min()-250,df.center_y.min()-250,df.center_x.max()+250,df.center_y.max()+250)
LAYERS={'topsis_equal_scores':'TOPSIS relative closeness (equal 50/50 weights), quintile classes',
        'monte_carlo_robustness':'Probability of top-10% membership across 1,000 random weight sets (w_LST ~ U(0.05,0.95))',
        'gi_hotspots':'Getis-Ord Gi* hot/cold spots of equal-weight TOPSIS score (queen contiguity)',
        'consensus_cells':'82 cells in top 10% under all three weighting scenarios'}
for t,desc in LAYERS.items():
    coldef=', '.join(f'"{k}" {sqltype(df[k])}' for k in cols)
    c.execute(f'CREATE TABLE "{t}" (fid INTEGER PRIMARY KEY AUTOINCREMENT NOT NULL, geom POLYGON, {coldef})')
    rows=[(geom(r.center_x,r.center_y),*[None if (isinstance(v,float) and np.isnan(v)) else (v.item() if hasattr(v,'item') else v) for v in r[cols]]) for _,r in df.iterrows()]
    c.executemany(f'INSERT INTO "{t}" (geom,{",".join(chr(34)+k+chr(34) for k in cols)}) VALUES ({",".join("?"*(len(cols)+1))})',rows)
    c.execute('INSERT INTO gpkg_contents (table_name,data_type,identifier,description,min_x,min_y,max_x,max_y,srs_id) VALUES (?,?,?,?,?,?,?,?,?)',(t,'features',t,desc,*ext,32636))
    c.execute('INSERT INTO gpkg_geometry_columns VALUES (?,?,?,?,?,?)',(t,'geom','POLYGON',32636,0,0))
# ---- styles
def sym(color,outline='255,255,255,255',ow='0.05'):
    return f'''<symbol type="fill" name="{{n}}" alpha="1" clip_to_extent="1" force_rhr="0"><layer class="SimpleFill" enabled="1" locked="0" pass="0"><Option type="Map">
<Option name="color" type="QString" value="{color}"/><Option name="outline_color" type="QString" value="{outline}"/><Option name="outline_style" type="QString" value="solid"/><Option name="outline_width" type="QString" value="{ow}"/><Option name="outline_width_unit" type="QString" value="MM"/><Option name="style" type="QString" value="solid"/></Option></layer></symbol>'''
def qml(field,cats):
    c_=''.join(f'<category render="true" symbol="{i}" value="{v}" label="{lab}" type="string"/>' for i,(v,lab,_) in enumerate(cats))
    s_=''.join(sym(col).replace('{n}',str(i)) for i,(_,_,col) in enumerate(cats))
    return f'''<!DOCTYPE qgis PUBLIC 'http://mrcc.com/qgis.dtd' 'SYSTEM'><qgis version="3.44.15" styleCategories="AllStyleCategories"><renderer-v2 type="categorizedSymbol" attr="{field}" symbollevels="0" enableorderby="0" forceraster="0" referencescale="-1"><categories>{c_}</categories><symbols>{s_}</symbols></renderer-v2><blendMode>0</blendMode><featureBlendMode>0</featureBlendMode><layerOpacity>1</layerOpacity></qgis>'''
cats_t=[('1 Very low',f'Very low ({qb[0]:.2f}–{qb[1]:.2f})','43,131,186,255'),('2 Low',f'Low ({qb[1]:.2f}–{qb[2]:.2f})','171,221,164,255'),('3 Moderate',f'Moderate ({qb[2]:.2f}–{qb[3]:.2f})','255,255,191,255'),('4 High',f'High ({qb[3]:.2f}–{qb[4]:.2f})','253,174,97,255'),('5 Very high',f'Very high ({qb[4]:.2f}–{qb[5]:.2f})','215,25,28,255')]
cats_m=[('1 Robust priority (p ≥ 0.9)','Robust priority (p ≥ 0.9)','165,0,38,255'),('2 Conditional priority (0.5 ≤ p < 0.9)','Conditional priority (0.5 ≤ p < 0.9)','244,109,67,255'),('3 Marginal (0 < p < 0.5)','Marginal (0 < p < 0.5)','254,224,144,255'),('4 Never in top 10%','Never in top 10%','230,230,230,255')]
cats_g=[('1 Hot spot 99%','Hot spot (99% confidence)','178,24,43,255'),('2 Hot spot 95%','Hot spot (95% confidence)','239,138,98,255'),('3 Hot spot 90%','Hot spot (90% confidence)','253,219,199,255'),('4 Not significant','Not significant','240,240,240,255'),('5 Cold spot 90%','Cold spot (90% confidence)','209,229,240,255'),('6 Cold spot 95%','Cold spot (95% confidence)','103,169,207,255'),('7 Cold spot 99%','Cold spot (99% confidence)','33,102,172,255')]
cats_c=[('Consensus top 10% (n = 82)','Consensus top 10% (n = 82)','215,25,28,255'),('Other urban cells','Other urban cells','225,225,225,255')]
c.execute('''CREATE TABLE layer_styles (id INTEGER PRIMARY KEY AUTOINCREMENT, f_table_catalog TEXT(256), f_table_schema TEXT(256), f_table_name TEXT(256), f_geometry_column TEXT(256), styleName TEXT(30), styleQML TEXT, styleSLD TEXT, useAsDefault BOOLEAN, description TEXT, owner TEXT(30), ui TEXT(30), update_time DATETIME DEFAULT (strftime('%Y-%m-%dT%H:%M:%fZ','now')))''')
for t,(f,cats) in {'topsis_equal_scores':('topsis_class',cats_t),'monte_carlo_robustness':('MC_class',cats_m),'gi_hotspots':('Gi_class',cats_g),'consensus_cells':('consensus_class',cats_c)}.items():
    c.execute('INSERT INTO layer_styles (f_table_catalog,f_table_schema,f_table_name,f_geometry_column,styleName,styleQML,styleSLD,useAsDefault,description,owner) VALUES (?,?,?,?,?,?,?,?,?,?)',('','',t,'geom',t+'_style',qml(f,cats),'',1,'URBLYS default style',''))
c.execute("INSERT INTO gpkg_contents (table_name,data_type,identifier,description,last_change) VALUES ('layer_styles','attributes','layer_styles','',strftime('%Y-%m-%dT%H:%M:%fZ','now'))")
con.commit(); con.close(); print('written',O)
