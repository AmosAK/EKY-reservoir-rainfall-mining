"""Other possible sediment sources as competing explanations (co-author review), and the 5 km buffer check.

Inputs
- data/eky_watershed_forest_loss.csv  (provenance/forest_loss.py): Hansen forest loss 2001-2024 outside SkyTruth mine land
- data/eky_watershed_roads_slope.csv  (earth_engine/eky_roads_slope.js; optional): road density and mean slope
- data/eky_skytruth_mining.csv         years since mining ended (2024 minus median last active year)
- data/eky_buffer_mining.csv           5 km and 10 km buffer mining
- data/eky_watershed_soils_k.csv       mean SSURGO soil K factor (ArcGIS Pro; optional)
- data/eky_watershed_geology_sgmc.csv  USGS SGMC generalized lithology shares (ArcGIS Pro; optional)
- data/eky_watershed_landcover.csv     NLCD developed land, 2001 and 2021
Outputs
- results/other_sources_vs_mining.csv  Spearman rho of each measure with mining and with reservoir median turbidity
- results/tableS2D_other_sources.csv   mining-level estimate with each measure added as a covariate (t, 8 df)
- results/buffer5_mining_level.csv     mining-level models with the 5 km buffer metric (t, 9 df)
- results/developed_change.csv         change in developed land, 2001-2021
"""
import os
import pandas as pd
from scipy.stats import spearmanr

from common import BASE, DATA, RES, SENSORS, fit, load, mining, mining_term

M = mining()
cov = pd.read_csv(f"{DATA}/eky_watershed_forest_loss.csv").set_index("lake")
VARS = {"forest_loss_nonmine_pct": 10.0, "forest_loss_nonmine_2015_2024_pct": 10.0}   # per 10 points
# years since mining ended: 2024 minus the median last year SkyTruth mapped each mined pixel as active mine land
sk = pd.read_csv(f"{DATA}/eky_skytruth_mining.csv").set_index("lake")
cov["years_since_mining"] = 2024 - sk.sky_median_last_year
VARS["years_since_mining"] = 10.0   # per 10 years
rs = f"{DATA}/eky_watershed_roads_slope.csv"
if os.path.exists(rs):
    r2 = pd.read_csv(rs).set_index("lake")
    cov = cov.join(r2[["road_km_per_km2", "mean_slope_deg"]])
    VARS.update({"road_km_per_km2": 1.0, "mean_slope_deg": 10.0})   # per 1 km/km2, per 10 degrees
else:
    print("roads/slope CSV not found; run earth_engine/eky_roads_slope.js to add them")
# soils: mean SSURGO K factor per watershed (ArcGIS Zonal Statistics; provenance/EKY_soils_k_zonal.csv, K x 100)
sk_ = f"{DATA}/eky_watershed_soils_k.csv"
if os.path.exists(sk_):
    cov = cov.join(pd.read_csv(sk_).set_index("lake")[["k_mean"]])
    VARS["k_mean"] = 0.05   # per 0.05 K units
# geology: USGS SGMC generalized lithology (ArcGIS Tabulate Intersection; provenance/EKY_geology_sgmc_tabulate.csv)
ge = f"{DATA}/eky_watershed_geology_sgmc.csv"
if os.path.exists(ge):
    cov = cov.join(pd.read_csv(ge).set_index("lake")[["carbonate_pct"]])
    VARS["carbonate_pct"] = 10.0   # per 10 points

med = pd.read_csv(f"{RES}/reservoir_medians_S2.csv", index_col=0)
med = med[med.S2_n_may_oct >= 20].S2_median_turb
rows = []
for v in VARS:
    x = cov[v].drop("Cave Run")
    for mname in ["ws_surface", "sky_ever"]:
        rho, p = spearmanr(x, M[mname].reindex(x.index))
        rows.append(dict(measure=v, against=mname, rho=rho, p=p))
    rho, p = spearmanr(x.reindex(med.index), med)
    rows.append(dict(measure=v, against="S2 May-Oct median turbidity", rho=rho, p=p))
C = pd.DataFrame(rows)
C.to_csv(f"{RES}/other_sources_vs_mining.csv", index=False)
print(cov.round(2).to_string()); print(C.round(3).to_string(index=False))

rows = []
for s in SENSORS:
    d0 = load(s)
    for v, k in VARS.items():
        d = d0.assign(cov=d0.lake.map(cov[v]) / k)
        for y in ["lturb", "lsec"]:
            m = fit(f"{y} ~ {BASE} + mine10 + cov", d)
            r = mining_term(m, "mine10", df=8)
            c = mining_term(m, "cov", df=8)
            rows.append(dict(sensor=s, covariate=v, response=y, mining_pct=r["estimate_pct"], mining_p_t=r["p_t"],
                             cov_pct_per_unit=c["estimate_pct"], cov_p_t=c["p_t"]))
R = pd.DataFrame(rows)
R.to_csv(f"{RES}/tableS2D_other_sources.csv", index=False)
print(R.round(3).to_string(index=False))

bf = pd.read_csv(f"{DATA}/eky_buffer_mining.csv")
b5 = bf[bf.radius_km == 5].set_index("lake").surface_pct
rows = []
for s in SENSORS:
    d = load(s).copy()
    d["mine10"] = d.lake.map(b5) / 10
    for y in ["lturb", "lsec"]:
        m = fit(f"{y} ~ {BASE} + mine10", d)
        rows.append(dict(sensor=s, metric="buf5_surface", response=y, **mining_term(m, "mine10")))
B = pd.DataFrame(rows)
B.to_csv(f"{RES}/buffer5_mining_level.csv", index=False)
print(B[["sensor", "response", "estimate_pct", "ci_lo", "ci_hi", "p_t"]].round(3).to_string(index=False))
x = b5.drop("Cave Run")
print("5 km vs watershed surface rho:", spearmanr(x, M["ws_surface"].reindex(x.index)),
      " 5 km vs 10 km rho:", spearmanr(x, M["buf10_surface"].reindex(x.index)))

# urban sprawl check: change in developed land, NLCD 2001 -> 2021
lc = pd.read_csv(f"{DATA}/eky_watershed_landcover.csv").pivot(index="lake", columns="year", values="developed_pct")
dev = pd.DataFrame({"developed_2001_pct": lc[2001], "developed_2021_pct": lc[2021], "developed_change_points": lc[2021] - lc[2001]})
dev.round(3).to_csv(f"{RES}/developed_change.csv")
print(dev.round(2).to_string())
