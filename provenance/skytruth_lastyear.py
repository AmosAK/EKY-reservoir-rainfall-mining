"""Last year each pixel was mapped as active mine land by SkyTruth (1985-2024), over the study area.
Usage: python provenance/skytruth_lastyear.py <skytruth_5072_folder> <out.tif>
Output value = year - 1984 (1 = 1985 ... 40 = 2024); 0 = never mapped as mine land.
"""
import glob, os, re, sys
import geopandas as gpd
import numpy as np
import rasterio
from rasterio.windows import from_bounds
root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
src, dst = sys.argv[1], sys.argv[2]
ws = gpd.read_file(os.path.join(root, "gis", "eky_reservoir_watersheds.gpkg")).to_crs(5072)
b = ws.total_bounds + np.array([-500, -500, 500, 500])
files = {int(re.search(r"(19[89]\d|20[0-2]\d)", os.path.basename(f)).group(1)): f
         for f in glob.glob(os.path.join(src, "**", "*.tif*"), recursive=True) if "PROVISIONAL" not in f.upper()}
last = None
for y in sorted(files):
    with rasterio.open(files[y]) as r:
        w = from_bounds(*b, r.transform); a = r.read(1, window=w, boundless=True, fill_value=0)
        tf = r.window_transform(w); prof = r.profile
    last = np.zeros(a.shape, "uint8") if last is None else last
    last[a > 0] = y - 1984
prof.update(driver="GTiff", height=last.shape[0], width=last.shape[1], transform=tf, dtype="uint8", count=1,
            nodata=0, compress="deflate", crs="EPSG:5072")
with rasterio.open(dst, "w", **prof) as o:
    o.write(last, 1)
