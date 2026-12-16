"""Table 6: seasonal Mann-Kendall trends (Sen's slope) by reservoir, both sensors,
Benjamini-Hochberg correction, and slopes versus watershed mining."""
import numpy as np
import pandas as pd
import pymannkendall as mk
from scipy.stats import spearmanr

from common import RES, SENSORS, load, mining

mine = mining()["ws_surface"]
rows = []
for sen in SENSORS:
    for v, name in [("turb", "Turbidity"), ("secchi", "Secchi depth")]:
        # each parameter uses its own in-domain flag
        d = load(sen, all_lakes=True, require_all=False)
        d = d[(d.img_date >= "2017-04-01") & d[v + "_in_domain"]].copy()
        d["lv"] = np.log10(d[v])
        d["m"] = d.img_date.dt.to_period("M")
        for lk, g in d.groupby("lake"):
            s = g.groupby("m").lv.median().reindex(pd.period_range("2017-04", "2026-09", freq="M"))
            nmon, nyr = int(s.notna().sum()), g.img_date.dt.year.nunique()
            if nmon < 24 or nyr < 6:
                rows.append(dict(sensor=sen, param=name, lake=lk, months=nmon, years=nyr))
                continue
            r = mk.seasonal_test(s.values, period=12)
            rows.append(dict(sensor=sen, param=name, lake=lk, months=nmon, years=nyr, tau=r.Tau, p=r.p,
                             sen_pct_yr=100 * (10 ** r.slope - 1)))
R = pd.DataFrame(rows)


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    n = len(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


# BH across all reservoir x parameter tests within each sensor
for sen in R.sensor.unique():
    k = (R.sensor == sen) & R.p.notna()
    R.loc[k, "p_BH"] = bh(R.loc[k, "p"])
R["mine_pct"] = R.lake.map(mine)
R.to_csv(f"{RES}/table6_mann_kendall.csv", index=False)

out = []
for sen in R.sensor.unique():
    for prm in ["Turbidity", "Secchi depth"]:
        z = R[(R.sensor == sen) & (R.param == prm)].dropna(subset=["sen_pct_yr"])
        r, p = spearmanr(z.mine_pct, z.sen_pct_yr)
        out.append(dict(sensor=sen, param=prm, lakes=len(z), n_sig_BH=int((z.p_BH < 0.05).sum()),
                        rho_vs_mining=r, p=p))
S = pd.DataFrame(out)
a = R[(R.sensor == "Sentinel-2") & (R.param == "Turbidity")].set_index("lake").sen_pct_yr
b = R[(R.sensor == "Landsat 8/9") & (R.param == "Turbidity")].set_index("lake").sen_pct_yr
j = pd.concat([a, b], axis=1, keys=["s2", "l"]).dropna()
r, p = spearmanr(j.s2, j.l)
S = pd.concat([S, pd.DataFrame([dict(sensor="S2 vs Landsat", param="Turbidity", lakes=len(j), rho_vs_mining=r, p=p)])])
S.to_csv(f"{RES}/trend_slopes_vs_mining.csv", index=False)
pd.set_option("display.width", 250)
print(R.pivot_table(index="lake", columns=["sensor", "param"], values="sen_pct_yr").round(1).to_string())
print(R[R.p_BH < 0.05][["sensor", "param", "lake", "sen_pct_yr", "p", "p_BH"]].round(4).to_string(index=False))
print(S.round(3).to_string(index=False))
