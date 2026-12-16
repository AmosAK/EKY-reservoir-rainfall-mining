"""Provenance: combines the 12 StreamStats downloads, checks areas and station containment (data/eky_watershed_check.csv).
Usage: python ws_check.py <folder of StreamStats downloads> <station list from earth_engine/eky_prism_drivers.js>"""
import geopandas as gpd, pandas as pd, glob, os, sys
from shapely.geometry import Point
root=sys.argv[1]
ST=[l.strip() for l in open(sys.argv[2])]
import re
rows=[]
for l in ST:
    m=re.match(r"\s*\['(.+?)', '(.+?)', (-?[\d.]+), (-?[\d.]+)\]",l)
    if m: rows.append((m[1],m[2],float(m[3]),float(m[4])))
st=gpd.GeoDataFrame(pd.DataFrame(rows,columns=['station','lake','lon','lat']),geometry=[Point(r[2],r[3]) for r in rows],crs=4326).to_crs(5070)
name={'MartinsFork':'Martins Fork','CranksCreek':'Cranks Creek','CannonCreek':'Cannon Creek','SmokyValley':'Smoky Valley','CaveRun':'Cave Run'}
out=[];allws=[]
for shp in sorted(glob.glob(root+'/*/layers/globalwatershed.shp')):
    k=shp.split('/')[-3].replace('_watershed','')
    lake=name.get(k,k)
    w=gpd.read_file(shp); pt=gpd.read_file(shp.replace('globalwatershed.shp','globalwatershedpoint.shp'))
    w=w.to_crs(5070); geom=w.union_all()
    a=geom.area/2.58999e6
    p=pt.to_crs(4326).geometry.iloc[0]
    s=st[st.lake==lake]
    inside=s.geometry.within(geom)
    out.append(dict(lake=lake,area_sqmi=round(a,2),area_km2=round(a*2.58999,1),outlet_lat=round(p.y,5),outlet_lon=round(p.x,5),n_parts=len(w),stations=len(s),stations_inside=int(inside.sum()),missing=';'.join(s.station[~inside])))
    allws.append(gpd.GeoDataFrame({'lake':[lake],'area_sqmi':[round(a,2)]},geometry=[geom],crs=5070))
df=pd.DataFrame(out); print(df.to_string())
pd.concat(allws).to_file(root+'/../EKY_watersheds_12.gpkg')
df.to_csv(root+'/../ws_check.csv',index=False)
