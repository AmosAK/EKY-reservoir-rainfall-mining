"""Table 1 and lake-level Spearman correlations (Section 4.1)."""
import pandas as pd
from scipy.stats import spearmanr

from common import DATA, RES, SENSORS, load, mining

M = mining()
rows, med = [], {}
for s in SENSORS:
    d = load(s, all_lakes=True)
    w = d[d.img_date.dt.month.between(5, 10)]
    g = w.groupby("lake").agg(n_may_oct=("turb", "size"), median_turb=("turb", "median"),
                              median_secchi=("secchi", "median"))
    g["n_all_seasons"] = d.groupby("lake").size()
    g["n_stations"] = d.groupby("lake").station.nunique()
    med[s] = g
    g.add_prefix(("S2_" if s == "Sentinel-2" else "L89_")).to_csv(
        f"{RES}/reservoir_medians_{'S2' if s == 'Sentinel-2' else 'L89'}.csv")

# Table 1
ws = pd.read_csv(DATA + "/eky_watershed_mining.csv").set_index("lake")
res = pd.read_csv(DATA + "/eky_reservoir_morphology_NID.csv").set_index("lake")
basin = {"Buckhorn": "Kentucky", "Dewey": "Big Sandy", "Martins Fork": "Upper Cumberland",
         "Cranks Creek": "Upper Cumberland", "Yatesville": "Big Sandy", "Fishtrap": "Big Sandy",
         "Cave Run": "Licking", "Grayson": "Little Sandy", "Paintsville": "Big Sandy",
         "Cannon Creek": "Upper Cumberland", "Chenoa": "Upper Cumberland", "Smoky Valley": "Tygarts Creek"}
s2 = med["Sentinel-2"]
T1 = pd.DataFrame({
    "basin": pd.Series(basin),
    "watershed_km2": res.streamstats_watershed_km2,
    "surface_mining_ws_pct": ws.surface_pct,
    "active_permits_ws_pct": ws.active_pct,
    "surface_mining_10km_pct": M["buf10_surface"],
    "S2_station_dates_may_oct": s2.n_may_oct,
    "S2_median_turbidity_NTU": s2.median_turb.round(2),
    "S2_median_secchi_m": s2.median_secchi.round(2),
}).sort_values("surface_mining_ws_pct", ascending=False)
T1.to_csv(f"{RES}/table1_reservoirs.csv")
print(T1.to_string())

# lake-level Spearman (reservoirs with >= 20 May-Oct dates)
for s, g in med.items():
    g = g[g.n_may_oct >= 20]
    for metric in ["ws_surface", "sky_ever", "sky_recent", "buf10_surface"]:
        for v in ["median_turb", "median_secchi"]:
            r, p = spearmanr(g[v], g.index.map(M[metric]))
            rows.append(dict(sensor=s, metric=metric, param=v, n_lakes=len(g), rho=r, p=p))
L = pd.DataFrame(rows)
L.to_csv(f"{RES}/lake_level_spearman.csv", index=False)
print(L.round(3).to_string(index=False))

# mining extent vs watershed area
area = res.streamstats_watershed_km2.reindex(ws.index)
r, p = spearmanr(ws.surface_pct.drop("Cave Run"), area.drop("Cave Run"))
r12, p12 = spearmanr(ws.surface_pct, area)
pd.DataFrame([dict(lakes=11, rho=r, p=p), dict(lakes=12, rho=r12, p=p12)]).to_csv(
    f"{RES}/mining_vs_watershed_area.csv", index=False)
print("mining vs watershed area: 11 lakes rho", round(r, 2), "p", round(p, 3), "| 12 lakes", round(r12, 2), round(p12, 3))

# between-reservoir spread of median turbidity (11 modelled reservoirs, all seasons)
import numpy as np
d11 = load("Sentinel-2")
sd = d11.groupby("lake").lturb.median().std()
pd.DataFrame([dict(sd_log10=sd, one_sd_pct=100 * (10 ** sd - 1))]).to_csv(f"{RES}/between_lake_spread.csv", index=False)
print("between-reservoir SD of median turbidity: %.0f%%" % (100 * (10 ** sd - 1)))
