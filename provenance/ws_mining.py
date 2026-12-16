"""Provenance: % of each StreamStats watershed under Kentucky mine permits (data/eky_watershed_mining.csv).
Inputs (not bundled): provenance_inputs/mines/KY_mine_permits.shp, exported from the Kentucky Energy and Environment
Cabinet permitted mine boundaries service (kygisserver.ky.gov, Ky_Permitted_Mine_Boundaries_WGS84WM); gis/eky_reservoir_watersheds.gpkg."""
import geopandas as gpd, pandas as pd, warnings; warnings.filterwarnings('ignore')
from shapely import make_valid
S='provenance_inputs/'
g=gpd.read_file(S+'mines/KY_mine_permits.shp')
g['geometry']=g.geometry.apply(lambda x: make_valid(x) if x is not None else x)
g=g[g.geometry.notna() & g.FeatCLS.notna()].to_crs(5070)
g['yr']=pd.to_datetime(g.DATE_ISS,errors='coerce').dt.year
ws=gpd.read_file('gis/eky_reservoir_watersheds.gpkg').to_crs(5070)
ky=gpd.read_file(S+'gis/ky_boundary.gpkg').to_crs(5070) if False else None
out=[]
for _,w in ws.iterrows():
    geom=w.geometry; A=geom.area
    c=g[g.intersects(geom)]
    def frac(sub):
        if len(sub)==0: return 0.0
        return sub.geometry.intersection(geom).union_all().area/A*100
    out.append({'lake':w.lake,'area_km2':round(A/1e6,1),'all_permits_pct':round(frac(c),2),
      'surface_pct':round(frac(c[c.FeatCLS=='SF']),2),'underground_pct':round(frac(c[c.FeatCLS=='UG']),2),
      'active_pct':round(frac(c[c.ACT_INAC=='Active']),2),'issued_2010plus_pct':round(frac(c[c.yr>=2010]),2),
      'n_permits':len(c)})
df=pd.DataFrame(out).sort_values('surface_pct',ascending=False)
df.to_csv(S+'ws_mining_PRIVATE.csv',index=False); print(df.to_string(index=False))
