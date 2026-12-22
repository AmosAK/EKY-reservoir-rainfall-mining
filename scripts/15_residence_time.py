"""Section 2.7 / 3.8: does nominal residence time modify the rain response?

Residence time = NID normal storage / (drainage area x mean runoff of the gauged watersheds, results/gauge_runoff.csv,
written by 14_inflow_discharge.py). Interaction with 7-day watershed rainfall, alone (t, 9 df) and with log
watershed area (t, 8 df).
Output: results/residence_time.csv, results/residence_time_models.csv
"""
import numpy as np
import pandas as pd

from common import DATA, RES, SENSORS, fit, load_ws, pct, t_p

mo = pd.read_csv(f"{DATA}/eky_reservoir_morphology_NID.csv").set_index("lake")
runoff = pd.read_csv(f"{RES}/gauge_runoff.csv").mean_runoff_mm_yr.mean()
mo["storage_per_area_mm"] = mo.normal_storage_1e6m3 / mo.streamstats_watershed_km2 * 1000
mo["residence_time_days"] = mo.storage_per_area_mm / runoff * 365.25
mo[["storage_per_area_mm", "residence_time_days"]].assign(runoff_mm_yr=runoff).to_csv(f"{RES}/residence_time.csv")
print(mo[["storage_per_area_mm", "residence_time_days"]].round(1).to_string())
area = pd.read_csv(f"{DATA}/eky_watershed_check.csv").set_index("lake").area_km2

rows = []
for s in SENSORS:
    d = load_ws(s)
    d["lt"] = np.log10(d.lake.map(mo.residence_time_days))
    d["lt"] -= d.groupby("lake").lt.first().mean()
    d["la"] = np.log10(d.lake.map(area))
    d["la"] -= d.groupby("lake").la.first().mean()
    base = "wrain7 + wrain1 + sin_m + cos_m + tmean_c + year_c"
    for y in ["lturb", "lsec"]:
        m1 = fit(f"{y} ~ {base.replace('wrain7', 'wrain7*lt')}", d, re="1+wrain7")
        m2 = fit(f"{y} ~ {base.replace('wrain7', 'wrain7*lt + wrain7*la')}", d, re="1+wrain7")
        rows.append(dict(sensor=s, response=y,
                         rainXrt_p_t9=t_p(m1.params["wrain7:lt"], m1.bse["wrain7:lt"]),
                         rainXrt_given_area_p_t8=t_p(m2.params["wrain7:lt"], m2.bse["wrain7:lt"], 8),
                         rainXarea_given_rt_p_t8=t_p(m2.params["wrain7:la"], m2.bse["wrain7:la"], 8)))
R = pd.DataFrame(rows)
R.to_csv(f"{RES}/residence_time_models.csv", index=False)
print(R.round(3).to_string(index=False))
