"""Current land cover (Annual NLCD 2024) on land SkyTruth mapped as mine land, by time since mining ended.
Answers: does land cover reflect the stage of regrowth after reclamation?

Inputs (not bundled):
    NLCD 2021 for the study area (earth_engine/eky_nlcd2021_export.js -> EKY_NLCD2021.tif, EPSG:5072, 30 m)
    SkyTruth last-active-year raster (provenance/skytruth_lastyear.py -> eky_skytruth_lastyear.tif;
        value = last year mapped as active mine land - 1984, 0 = never mined)
Usage:
    python provenance/minedland_landcover.py <NLCD tif> <eky_skytruth_lastyear.tif> [NLCD year, default 2024] [output name]
    The NLCD 2021 comparison: python provenance/minedland_landcover.py EKY_NLCD2021.tif eky_skytruth_lastyear.tif 2021 eky_minedland_landcover_nlcd2021.csv
    (NLCD: Annual NLCD Collection 1.1, 2024, exported with earth_engine/eky_annual_nlcd_latest_export.js)
Output:
    data/eky_minedland_landcover.csv  (% of mined land in each NLCD group, by watershed and by time since mining)
"""
import os, sys
import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.mask import mask
from rasterio.warp import reproject, Resampling

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
nlcd_f, last_f = sys.argv[1], sys.argv[2]
GROUPS = {"forest": [41, 42, 43], "shrub_herbaceous": [52, 71], "barren": [31], "developed": [21, 22, 23, 24],
          "agriculture": [81, 82], "water_wetland": [11, 90, 95]}
# years before the NLCD map (2021); land last mapped as active in 2021-2024 was still being mined (or not yet mined) in 2021
NLCD_YEAR = int(sys.argv[3]) if len(sys.argv) > 3 else 2024
AGE = [("1-5", 1, 5), ("6-15", 6, 15), ("16-25", 16, 25), (">25", 26, 99), ("still active", -99, 0)]
ws = gpd.read_file(os.path.join(root, "gis", "eky_reservoir_watersheds.gpkg")).to_crs(5072)
rows = []
with rasterio.open(nlcd_f) as N, rasterio.open(last_f) as L:
    for _, w in ws.iterrows():
        nl, tf = mask(N, [w.geometry], crop=True, filled=True, nodata=0)
        nl = nl[0]
        last = np.zeros(nl.shape, "uint8")
        reproject(L.read(1), last, src_transform=L.transform, src_crs=L.crs, dst_transform=tf, dst_crs=N.crs,
                  resampling=Resampling.mode)
        yrs = np.where(last > 0, NLCD_YEAR - (last.astype(int) + 1984), -999)
        inside = nl > 0
        for lab, a, b in AGE + [("all", -99, 99)]:
            sel = inside & (yrs >= a) & (yrs <= b)
            n = int(sel.sum())
            row = dict(lake=w["lake"], age_class=lab, mined_pixels=n,
                       pct_of_watershed=100 * n / inside.sum())
            for g, codes in GROUPS.items():
                row[g + "_pct"] = 100 * np.isin(nl[sel], codes).sum() / n if n else np.nan
            rows.append(row)
out = pd.DataFrame(rows)
# pooled over all 12 watersheds
pool = []
for lab in [a[0] for a in AGE] + ["all"]:
    z = out[out.age_class == lab]
    n = z.mined_pixels.sum()
    r = dict(lake="All 12 watersheds", age_class=lab, mined_pixels=n, pct_of_watershed=np.nan)
    for g in GROUPS:
        r[g + "_pct"] = (z[g + "_pct"].fillna(0) * z.mined_pixels).sum() / n
    pool.append(r)
out = pd.concat([out, pd.DataFrame(pool)]).round(2)
name = sys.argv[4] if len(sys.argv) > 4 else "eky_minedland_landcover.csv"
out.to_csv(os.path.join(root, "data", name), index=False)
print(out[out.lake == "All 12 watersheds"].to_string(index=False))
print(out[out.age_class == "all"][["lake", "mined_pixels", "pct_of_watershed", "forest_pct", "shrub_herbaceous_pct", "barren_pct"]].to_string(index=False))
