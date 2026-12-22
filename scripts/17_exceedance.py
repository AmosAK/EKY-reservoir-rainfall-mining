"""Section 2.7 / 3.8, Table 12: probability that Sentinel-2 turbidity exceeds twice its reservoir-month median, by
7-day watershed rainfall and watershed size, with reservoir-bootstrap intervals and a logistic GEE.
Output: results/exceedance_by_rain.csv, results/exceedance_gee.csv
"""
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf

from common import DATA, RES, load_ws

d = load_ws("Sentinel-2")
d["month"] = d.img_date.dt.month
d["exceed"] = (d.turb > 2 * d.groupby(["lake", "month"]).turb.transform("median")).astype(int)
area = pd.read_csv(f"{DATA}/eky_watershed_check.csv").set_index("lake").area_km2
d["area"] = d.lake.map(area)
d["size"] = np.where(d.area < 100, "small", np.where(d.area >= 500, "large", "medium"))
d["rcls"] = pd.cut(d.wppt_7d, [-1, 5, 25, 50, 1e9], labels=["<5 mm", "5-25 mm", "25-50 mm", ">=50 mm"])
rng = np.random.default_rng(7)
rows = []
for sz in ["small", "large", "all"]:
    g0 = d if sz == "all" else d[d["size"] == sz]
    lakes = g0.lake.unique()
    for c in g0.rcls.cat.categories:
        g = g0[g0.rcls == c]
        bs = []
        for _ in range(2000):
            gg = pd.concat([g[g.lake == lk] for lk in rng.choice(lakes, len(lakes), replace=True)])
            if len(gg):
                bs.append(gg.exceed.mean())
        rows.append(dict(size=sz, rain7=c, n=len(g), lakes=g.lake.nunique(), p_exceed=100 * g.exceed.mean(),
                         ci_lo=100 * np.percentile(bs, 2.5), ci_hi=100 * np.percentile(bs, 97.5)))
E_ = pd.DataFrame(rows)
E_.to_csv(f"{RES}/exceedance_by_rain.csv", index=False)
print("overall exceedance", round(d.exceed.mean(), 4))
print(E_.round(1).to_string(index=False))
d["la"] = np.log10(d.area)
gee = smf.gee("exceed ~ wrain7*la + sin_m + cos_m", groups="lake", data=d, family=sm.families.Binomial()).fit()
pd.DataFrame({"coef": gee.params, "se": gee.bse, "p": gee.pvalues}).to_csv(f"{RES}/exceedance_gee.csv")
print(gee.summary().tables[1])
