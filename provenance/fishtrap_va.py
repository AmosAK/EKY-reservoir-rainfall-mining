"""Provenance: adds current Virginia permits (gis/va_current_permits_fishtrap.gpkg, Virginia DOE DMLR) to Fishtrap.
Inputs as in ws_mining.py."""
import geopandas as gpd, pandas as pd, numpy as np, warnings; warnings.filterwarnings('ignore')
from shapely import make_valid
S='provenance_inputs/'; O='data/'
va=gpd.read_file('gis/va_current_permits_fishtrap.gpkg').to_crs(5070)
mt=va.MineTypes.fillna('').str.lower(); op=va.Operation.fillna('').str.lower()
surf=mt.str.contains('surface|strip|contour|auger|area|mtn') | op.str.contains('surface|strip|remining|highwall')
known=(mt!='')|(op!='')
va['cls']=np.where(surf,'SF',np.where(known,'UG','unknown'))
va['active']=va.PermitStat.eq('A'); va['recent']=pd.to_datetime(va.OrigIssue,errors='coerce').dt.year>=2010
print(va.cls.value_counts().to_dict(),'active',int(va.active.sum()),'recent',int(va.recent.sum()))
va[['PermitNo','Operation','MineTypes','PermitStat','OrigIssue','cls','active','recent']].to_csv(O+'va_fishtrap_permit_classification.csv',index=False)
ky=gpd.read_file(S+'mines/KY_mine_permits.shp'); ky['geometry']=ky.geometry.apply(lambda x: make_valid(x) if x is not None else x)
ky=ky[ky.geometry.notna()&ky.FeatCLS.notna()].to_crs(5070); ky['yr']=pd.to_datetime(ky.DATE_ISS,errors='coerce').dt.year
ws=gpd.read_file('gis/eky_reservoir_watersheds.gpkg').to_crs(5070); geom=ws[ws.lake=='Fishtrap'].geometry.iloc[0]; A=geom.area
ky=ky[ky.intersects(geom)]
def pct(parts):
    parts=[p for p in parts if len(p)]
    if not parts: return 0.0
    u=pd.concat([p.geometry for p in parts]).intersection(geom).union_all(); return 100*u.area/A
sets={'all_permits_pct':(ky,va),'surface_pct':(ky[ky.FeatCLS=='SF'],va[va.cls=='SF']),'underground_pct':(ky[ky.FeatCLS=='UG'],va[va.cls=='UG']),
      'active_pct':(ky[ky.ACT_INAC=='Active'],va[va.active]),'issued_2010plus_pct':(ky[ky.yr>=2010],va[va.recent])}
row={k:(round(pct([a]),2),round(pct([b]),2),round(pct([a,b]),2)) for k,(a,b) in sets.items()}
for k,v in row.items(): print(f'{k:22s} KY-only {v[0]:6.2f}  VA-only {v[1]:6.2f}  KY+VA {v[2]:6.2f}')
wm=pd.read_csv(O+'eky_watershed_mining.csv'); wm.to_csv(O+'eky_watershed_mining_KYonly.csv',index=False)
for k,v in row.items(): wm.loc[wm.lake=='Fishtrap',k]=v[2]
wm.loc[wm.lake=='Fishtrap','n_permits']=int(wm.loc[wm.lake=='Fishtrap','n_permits'].iloc[0])+len(va)
wm.to_csv(O+'eky_watershed_mining.csv',index=False); print(wm.sort_values('surface_pct',ascending=False)[['lake','all_permits_pct','surface_pct','underground_pct','active_pct','issued_2010plus_pct']].to_string(index=False))
