"""Land cover (NLCD) as a competing explanation for the mining association (Section 3.5, Table S5 panel D).

Input: data/eky_watershed_nlcd.csv (from earth_engine/eky_nlcd_landcover.js; one row per watershed and NLCD year,
with pixel counts per NLCD class in columns c11, c21, ...). Writes the class shares per watershed and year, then refits
the mining-level models with each land-cover share (2021) added as a reservoir-level covariate (t, 8 df).
"""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

from common import BASE, DATA, RES, SENSORS, fit, load, mining, mining_term

GROUPS = {
    "forest": [41, 42, 43],
    "developed": [21, 22, 23, 24],
    "barren": [31],
    "shrub_herbaceous": [52, 71],   # includes much reclaimed mine land
    "agriculture": [81, 82],
    "water_wetland": [11, 90, 95],
}

raw = pd.read_csv(f"{DATA}/eky_watershed_nlcd.csv")
rows = []
for _, r in raw.iterrows():
    h = {int(c[1:]): r[c] for c in raw.columns if c.startswith("c") and c[1:].isdigit()}
    tot = sum(h.values())
    row = dict(lake=r.lake, year=int(r.year), pixels=tot)
    for g, codes in GROUPS.items():
        row[g + "_pct"] = 100 * sum(h.get(c, 0) for c in codes) / tot
    rows.append(row)
LC = pd.DataFrame(rows).sort_values(["lake", "year"])
LC.to_csv(f"{DATA}/eky_watershed_landcover.csv", index=False)
lc21 = LC[LC.year == LC.year.max()].set_index("lake")
lc01 = LC[LC.year == LC.year.min()].set_index("lake")
lc21["forest_change_pct"] = lc21.forest_pct - lc01.forest_pct
print(lc21.round(2).to_string())

M = mining()
# land cover vs mining (11 modelled reservoirs)
cors = []
for v in ["forest_pct", "developed_pct", "barren_pct", "shrub_herbaceous_pct", "agriculture_pct", "forest_change_pct"]:
    for mname in ["ws_surface", "sky_ever"]:
        x = lc21[v].drop("Cave Run")
        rho, p = spearmanr(x, M[mname].reindex(x.index))
        cors.append(dict(landcover=v, mining=mname, rho=rho, p=p))
pd.DataFrame(cors).to_csv(f"{RES}/landcover_vs_mining.csv", index=False)
print(pd.DataFrame(cors).round(3).to_string(index=False))

# mining level with each land-cover share as covariate
rows = []
for s in SENSORS:
    d0 = load(s)
    for v in ["forest_pct", "developed_pct", "shrub_herbaceous_pct", "agriculture_pct"]:
        d = d0.assign(cov=d0.lake.map(lc21[v]) / 10)
        for y in ["lturb", "lsec"]:
            m = fit(f"{y} ~ {BASE} + mine10 + cov", d)
            r = mining_term(m, "mine10", df=8)
            c = mining_term(m, "cov", df=8)
            rows.append(dict(sensor=s, covariate=v, response=y, mining_pct=r["estimate_pct"], mining_p_t=r["p_t"],
                             cov_pct_per10=c["estimate_pct"], cov_p_t=c["p_t"]))
R = pd.DataFrame(rows)
R.to_csv(f"{RES}/tableS2D_landcover.csv", index=False)
print(R.round(3).to_string(index=False))
