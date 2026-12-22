"""Provenance: SkyTruth mine land weighted by distance to each reservoir's stations -> data/eky_distance_weighted_mining.csv.

Input (not bundled): provenance_inputs/eky_skytruth_lastyear.tif, the last year each pixel was mapped as mine land
(provenance/skytruth_lastyear.py; EPSG:5072, about 25 m). Mine land is aggregated to 4 x 4 blocks (about 100 m) as the
mined fraction of each block; each block is weighted by inverse distance to the nearest station of that reservoir
(distances < 1 km set to 1 km) or by exp(-d / L) with L = 5 or 10 km.
"""
import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import rasterize
from scipy.ndimage import distance_transform_edt

F = 4
r = rasterio.open("provenance_inputs/eky_skytruth_lastyear.tif")
full = r.read(1)
H, W = (full.shape[0] // F) * F, (full.shape[1] // F) * F
a = (full[:H, :W] > 0).reshape(H // F, F, W // F, F).mean(axis=(1, 3))
tr = r.transform * r.transform.scale(F, F)
cell_km = abs(tr.a) / 1000
ws = gpd.read_file("gis/eky_reservoir_watersheds.gpkg").to_crs(r.crs)
st = pd.read_csv("data/paper1/eky_stations.csv")
stg = gpd.GeoDataFrame(st, geometry=gpd.points_from_xy(st.longitude, st.latitude), crs=4326).to_crs(r.crs)
rows = []
for _, w in ws.iterrows():
    msk = rasterize([(w.geometry, 1)], out_shape=a.shape, transform=tr, fill=0, dtype="uint8").astype(bool)
    seed = np.ones(a.shape, bool)
    for p in stg[stg.lake == w.lake].geometry:
        c = ~tr * (p.x, p.y)
        seed[int(c[1]), int(c[0])] = False
    dist = distance_transform_edt(seed)[msk] * cell_km
    mm = a[msk]
    row = dict(lake=w.lake, unweighted_pct=100 * mm.mean(),
               idw_pct=100 * (mm / np.maximum(dist, 1)).sum() / (1 / np.maximum(dist, 1)).sum())
    for L in (5, 10):
        wt = np.exp(-dist / L)
        row[f"exp{L}km_pct"] = 100 * (mm * wt).sum() / wt.sum()
    row["median_distance_km"] = np.median(dist)
    rows.append(row)
pd.DataFrame(rows).round(3).to_csv("data/eky_distance_weighted_mining.csv", index=False)
print(pd.DataFrame(rows).round(2).to_string(index=False))
