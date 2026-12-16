"""SkyTruth annual surface-mining extent (MTM_Annual_Extent, 1985-2024) per reservoir watershed.

Input (not bundled; download "Yearly GeoTIFF" from https://www.skytruth.org/mtr-data-files/ and unzip):
    provenance_inputs/skytruth_yearly/   the GeoTIFF/5072 folder (EPSG:5072, ~25 m): one file per year,
                                         pixel value = year if mapped as active mine land, else 0
Usage:
    python provenance/skytruth_mining.py provenance_inputs/skytruth_yearly
Outputs:
    data/eky_skytruth_mining_by_year.csv   % of each watershed newly or actively mapped as mine land, by year
    data/eky_skytruth_mining.csv           summary metrics per watershed
Percentages are pixel fractions inside each watershed; EPSG:5072 (CONUS Albers) is an equal-area projection.
"""
import glob
import os
import re
import sys

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.mask import mask

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
src = sys.argv[1] if len(sys.argv) > 1 else os.path.join(root, "provenance_inputs", "skytruth_yearly")
files = {}
for f in glob.glob(os.path.join(src, "**", "*.tif*"), recursive=True):
    if "PROVISIONAL" in os.path.basename(f).upper():
        continue  # 2025 layer is provisional
    m = re.search(r"(19[89]\d|20[0-2]\d)", os.path.basename(f))
    if m:
        files[int(m.group(1))] = f
years = sorted(files)
assert years, f"no yearly GeoTIFFs found in {src}"
print("years", years[0], "-", years[-1], len(years), "files")

ws = gpd.read_file(os.path.join(root, "gis", "eky_reservoir_watersheds.gpkg"))
rows, stacks = [], {}
for y in years:
    with rasterio.open(files[y]) as r:
        w = ws.to_crs(r.crs)
        for _, g in w.iterrows():
            arr, _ = mask(r, [g.geometry], crop=True, filled=False)
            a = arr[0]
            inside = ~np.ma.getmaskarray(a)
            mined = inside & (np.ma.filled(a, 0) > 0)
            stacks.setdefault(g.lake, []).append(mined)
            rows.append(dict(lake=g.lake, year=y, pixels=int(inside.sum()), mined_pixels=int(mined.sum()),
                             mined_pct=100 * mined.sum() / inside.sum()))
by = pd.DataFrame(rows)
by.to_csv(os.path.join(root, "data", "eky_skytruth_mining_by_year.csv"), index=False)

out = []
for lake, st in stacks.items():
    st = np.stack(st)                      # (years, rows, cols)
    yr = np.array(years)[:, None, None]
    n_in = by[(by.lake == lake)].pixels.iloc[0]
    ever = st.any(0)
    recent = st[(np.array(years) >= 2015)].any(0)
    last = np.where(st, yr, 0).max(0)
    first = np.where(st, yr, 9999).min(0)
    out.append(dict(lake=lake,
                    sky_ever_pct=100 * ever.sum() / n_in,                       # ever mapped as mine land 1985-2024
                    sky_recent_pct=100 * recent.sum() / n_in,                   # mapped in 2015-2024
                    sky_pre2000_only_pct=100 * (ever & (last < 2000)).sum() / n_in,
                    sky_median_last_year=float(np.median(last[ever])) if ever.any() else np.nan,
                    sky_median_first_year=float(np.median(first[ever])) if ever.any() else np.nan))
S = pd.DataFrame(out).sort_values("sky_ever_pct", ascending=False)
S.to_csv(os.path.join(root, "data", "eky_skytruth_mining.csv"), index=False)
print(S.round(2).to_string(index=False))
