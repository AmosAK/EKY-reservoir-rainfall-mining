"""Time-varying test with SkyTruth annual mining: does the area of the watershed mapped as active mine land in
a given year track water quality within each reservoir? (Section 3.6)

active_pct = % of the watershed mapped as active mine land by SkyTruth in the image year (images 2017-2024),
or in the previous year (lag-1; images 2017-2025). It is split into each reservoir's mean (between-reservoir
part) and the yearly deviation from that mean (within-reservoir part). The within part is tested in mixed models
with a shared or lake-specific trend, and with reservoir fixed effects and SEs clustered by reservoir.
"""
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import t as tdist

from common import BASE, DATA, RES, RESP, SENSORS, fit, load, pct

by = pd.read_csv(f"{DATA}/eky_skytruth_mining_by_year.csv")
act = by.set_index(["lake", "year"]).mined_pct
rows, loo = [], []
for s in SENSORS:
    d0 = load(s)
    for lag in [0, 1]:
        d = d0.copy()
        d["myear"] = d.img_date.dt.year - lag
        d = d[d.myear <= 2024].copy()
        d["active"] = [act.get((l, y), np.nan) for l, y in zip(d.lake, d.myear)]
        d = d.dropna(subset=["active"])
        d["act_between"] = d.groupby("lake").active.transform("mean")
        d["act_within"] = d.active - d.act_between
        for y in RESP:
            for slope in [False, True]:
                m = fit(f"{y} ~ {BASE} + act_between + act_within", d, re="1+year_c" if slope else "1")
                rows.append(dict(sensor=s, lag=lag, response=y, model="mixed, " + ("lake-specific trend" if slope else "shared trend"),
                                 n=len(d), coef=m.params["act_within"], pct_per_point=pct(m.params["act_within"]),
                                 p=m.pvalues["act_within"]))
            fe = smf.ols(f"{y} ~ {BASE} + act_within + C(lake)", d).fit(
                cov_type="cluster", cov_kwds={"groups": d.lake.astype("category").cat.codes})
            G = d.lake.nunique()
            rows.append(dict(sensor=s, lag=lag, response=y, model="reservoir FE, SE clustered by reservoir", n=len(d),
                             coef=fe.params["act_within"], pct_per_point=pct(fe.params["act_within"]),
                             p=fe.pvalues["act_within"],
                             p_t_clusters=2 * (1 - tdist.cdf(abs(fe.params["act_within"] / fe.bse["act_within"]), G - 1))))
            # leave one reservoir out (fixed-effects model, small-sample t on clusters - 1 df)
            for drop in sorted(d.lake.unique()):
                e = d[d.lake != drop].copy()
                e["act_within"] = e.active - e.groupby("lake").active.transform("mean")
                f2 = smf.ols(f"{y} ~ {BASE} + act_within + C(lake)", e).fit(
                    cov_type="cluster", cov_kwds={"groups": e.lake.astype("category").cat.codes})
                G2 = e.lake.nunique()
                loo.append(dict(sensor=s, lag=lag, response=y, dropped=drop, pct_per_point=pct(f2.params["act_within"]),
                                p_t_clusters=2 * (1 - tdist.cdf(abs(f2.params["act_within"] / f2.bse["act_within"]), G2 - 1))))
R = pd.DataFrame(rows)
R.to_csv(f"{RES}/table9_active_mining_within.csv", index=False)
pd.DataFrame(loo).to_csv(f"{RES}/table9_active_mining_leave_one_out.csv", index=False)
pd.set_option("display.width", 250)
print(R.round(4).to_string(index=False))
