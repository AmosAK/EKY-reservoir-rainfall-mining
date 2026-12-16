"""Table 4: Sentinel-2 turbidity anomaly after >= 25 mm storms, by mining class,
and Figure 7 data (turbidity by 7-day rainfall class)."""
import numpy as np
import pandas as pd

from common import LESS, MORE, RES, load

rows = []
for sensor in ["Sentinel-2", "Landsat 8/9"]:
    d = load(sensor)
    d["anom"] = d.lturb - d.groupby(["lake", d.img_date.dt.month]).lturb.transform("median")
    # days since the most recent >= 25 mm day (same day counts as 0)
    d["lag"] = np.where(d.ppt_0d >= 25, 0, d.days_since_25mm)
    d["cls"] = np.where(d.lake.isin(MORE), "More-mined (>= 13%)",
                        np.where(d.lake.isin(LESS), "Less-mined (< 8%)", "mid"))
    e = d[(d.lag <= 30) & (d.cls != "mid")].copy()
    e["lagbin"] = pd.cut(e.lag, [-1, 3, 7, 14, 30], labels=["0-3", "4-7", "8-14", "15-30"])
    t = e.groupby(["cls", "lagbin"], observed=True).anom.agg(["median", "size"]).reset_index()
    t["anomaly_pct"] = 100 * (10 ** t["median"] - 1)
    t.insert(0, "sensor", sensor)
    rows.append(t)
    if sensor == "Sentinel-2":
        print(t.round(2).to_string(index=False))
        # Figure 7 data: turbidity by rain class
        f = d[d.cls != "mid"].copy()
        f["rain_class"] = pd.cut(f.ppt_7d, [-0.1, 5, 20, 50, 1e4], labels=["0-5", "5-20", "20-50", ">50"])
        g = f.groupby(["cls", "rain_class"], observed=True).turb.describe(percentiles=[.25, .5, .75])
        g.to_csv(f"{RES}/turbidity_by_rain_class_S2.csv")
        print(g[["count", "25%", "50%", "75%"]].round(2))
T = pd.concat(rows)
T.to_csv(f"{RES}/table4_storm_recovery.csv", index=False)
