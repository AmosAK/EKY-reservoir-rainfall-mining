"""Forest loss (Hansen Global Forest Change v1.12, 2001-2024) in each reservoir watershed,
excluding land ever mapped as mine land by SkyTruth, as a proxy for logging and other clearing.

Inputs (not bundled):
    Hansen GFC-2024-v1.12 tiles for 40N_090W: lossyear and treecover2000
        https://storage.googleapis.com/earthenginepartners-hansen/GFC-2024-v1.12/Hansen_GFC-2024-v1.12_{layer}_40N_090W.tif
    SkyTruth yearly GeoTIFFs (EPSG:5072 folder), as for provenance/skytruth_mining.py
Usage:
    python provenance/forest_loss.py <hansen_folder> <skytruth_5072_folder>
Output:
    data/eky_watershed_forest_loss.csv
Forest = tree cover >= 30% in 2000. Areas use latitude-weighted pixel areas (Hansen grid is 0.00025 deg).
"""
import glob, os, re, sys
import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.mask import mask
from rasterio.warp import reproject, Resampling

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
hdir, sdir = sys.argv[1], sys.argv[2]
LY = os.path.join(hdir, "lossyear.tif"); TC = os.path.join(hdir, "treecover2000.tif")
sky = {}
for f in glob.glob(os.path.join(sdir, "**", "*.tif*"), recursive=True):
    if "PROVISIONAL" in os.path.basename(f).upper():
        continue
    m = re.search(r"(19[89]\d|20[0-2]\d)", os.path.basename(f))
    if m:
        sky[int(m.group(1))] = f
ws = gpd.read_file(os.path.join(root, "gis", "eky_reservoir_watersheds.gpkg"))
rows = []
for _, w in ws.iterrows():
    g4326 = gpd.GeoSeries([w.geometry], crs=ws.crs).to_crs(4326)
    with rasterio.open(LY) as r:
        ly, tf = mask(r, g4326, crop=True, filled=True, nodata=255)
        ly = ly[0]
    with rasterio.open(TC) as r:
        tc, _ = mask(r, g4326, crop=True, filled=True, nodata=255)
        tc = tc[0]
    inside = tc != 255
    # SkyTruth: ever mapped as mine land 1985-2024, resampled (max) onto the Hansen grid
    g5072 = gpd.GeoSeries([w.geometry], crs=ws.crs).to_crs(5072)
    ever = None
    for y, f in sorted(sky.items()):
        with rasterio.open(f) as r:
            a, t5 = mask(r, g5072, crop=True, filled=True, nodata=0)
            ever = (a[0] > 0) if ever is None else (ever | (a[0] > 0))
    mined = np.zeros(ly.shape, dtype="uint8")
    reproject(ever.astype("uint8"), mined, src_transform=t5, src_crs="EPSG:5072",
              dst_transform=tf, dst_crs="EPSG:4326", resampling=Resampling.max)
    # latitude-weighted pixel area (m2)
    lat = tf.f + (np.arange(ly.shape[0]) + 0.5) * tf.e
    pa = (111320 * 0.00025) ** 2 * np.cos(np.radians(lat))[:, None] * np.ones(ly.shape)
    A = pa[inside].sum()
    forest = inside & (tc >= 30)
    loss = forest & (ly >= 1) & (ly <= 24)
    nm = loss & (mined == 0)
    rows.append(dict(lake=w["lake"], area_km2=A / 1e6,
                     forest2000_pct=100 * pa[forest].sum() / A,
                     forest_loss_all_pct=100 * pa[loss].sum() / A,
                     forest_loss_nonmine_pct=100 * pa[nm].sum() / A,
                     forest_loss_nonmine_2015_2024_pct=100 * pa[nm & (ly >= 15)].sum() / A))
    print(rows[-1])
out = pd.DataFrame(rows).round(3)
out.to_csv(os.path.join(root, "data", "eky_watershed_forest_loss.csv"), index=False)
print(out.to_string(index=False))
