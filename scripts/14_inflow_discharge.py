"""Section 2.7 / 3.8: inflow discharge versus rainfall at the four reservoirs with an upstream USGS gauge.

Input: data/eky_usgs_daily_discharge.csv (USGS NWIS daily mean discharge, parameter 00060).
Output: results/discharge_vs_rain_models.csv, results/gauge_runoff.csv
"""
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

from common import DATA, RES, SENSORS, load_ws, pct

GAUGE = {"Buckhorn": "03280700", "Dewey": "03210000", "Yatesville": "03215410", "Martins Fork": "03400785"}
AREA_MI2 = {"03280700": 61.3, "03210000": 56.3, "03215410": 79.23}  # NWIS drainage areas
Q = pd.read_csv(f"{DATA}/eky_usgs_daily_discharge.csv", dtype={"site_no": str}, parse_dates=["date"])

feat = []
for lake, site in GAUGE.items():
    q = Q[Q.site_no == site].set_index("date").discharge_cfs.asfreq("D")
    feat.append(pd.DataFrame({"lake": lake, "q7": q.rolling(7, min_periods=6).mean().shift(1), "q1": q.shift(1)},
                             index=q.index).reset_index().rename(columns={"date": "img_date"}))
F = pd.concat(feat)


def ml(f, d):
    best = None
    for meth in ["lbfgs", "powell", "nm"]:
        try:
            m = smf.mixedlm(f, d, groups=d["lake"], vc_formula={"station": "0+C(station)"}).fit(
                reml=False, method=meth, maxiter=5000)
            if best is None or m.llf > best.llf:
                best = m
        except Exception:
            pass
    return best


rows = []
for s in SENSORS:
    d = load_ws(s)
    d = d[d.lake.isin(GAUGE)].merge(F, on=["lake", "img_date"], how="left").dropna(subset=["q7", "q1"]).copy()
    d["lq7"], d["lq1"] = np.log10(d.q7 + 0.1), np.log10(d.q1 + 0.1)
    common = "sin_m + cos_m + tmean_c + year_c"
    for y in ["lturb", "lsec"]:
        mA = ml(f"{y} ~ wrain7 + wrain1 + {common}", d)
        mB = ml(f"{y} ~ lq7 + lq1 + {common}", d)
        mC = ml(f"{y} ~ wrain7 + wrain1 + lq7 + lq1 + {common}", d)
        p10, p90 = d.groupby("lake").lq7.quantile(0.1).mean(), d.groupby("lake").lq7.quantile(0.9).mean()
        rows.append(dict(sensor=s, response=y, n=len(d), lakes=d.lake.nunique(),
                         llf_rain=mA.llf, llf_discharge=mB.llf, llf_both=mC.llf,
                         rain_effect_pct=pct(mA.params["wrain7"], np.log1p(50)), rain_p=mA.pvalues["wrain7"],
                         q7_effect_p10_to_p90_pct=pct(mB.params["lq7"] * (p90 - p10)), q7_p=mB.pvalues["lq7"],
                         rain_p_given_q=mC.pvalues["wrain7"], q7_p_given_rain=mC.pvalues["lq7"]))
R = pd.DataFrame(rows)
R.to_csv(f"{RES}/discharge_vs_rain_models.csv", index=False)
print(R.round(4).to_string(index=False))

ro = [dict(site_no=s, mean_runoff_mm_yr=Q[Q.site_no == s].discharge_cfs.mean() * 0.0283168 * 86400 * 365.25
           / (a * 2.58999e6) * 1000) for s, a in AREA_MI2.items()]
pd.DataFrame(ro).to_csv(f"{RES}/gauge_runoff.csv", index=False)
print(pd.DataFrame(ro).round(0).to_string(index=False))
