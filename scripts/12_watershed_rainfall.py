"""Section 3.7, Table 11 (rows 1-2): station versus watershed-mean rainfall.

Refits the main rain, mining, rain x mining and rain x watershed-size models with 7-day and 1-day rainfall averaged
over each delineated watershed (data/eky_prism_watershed_daily.csv) instead of at the stations.
Output: results/watershed_vs_station_rain.csv, results/watershed_station_rain_correlation.csv
"""
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

from common import DATA, RES, SENSORS, fit, load_ws, pct, t_p

K50 = np.log1p(50)
area = pd.read_csv(f"{DATA}/eky_watershed_check.csv").set_index("lake").area_km2


def ml(f, d):
    """Maximum-likelihood fit for comparing rainfall sources: best of three optimizers."""
    best = None
    for meth in ["lbfgs", "powell", "nm"]:
        try:
            m = smf.mixedlm(f, d, groups=d["lake"], vc_formula={"station": "0+C(station)"}).fit(
                reml=False, method=meth, maxiter=5000)
        except Exception:
            continue
        if np.isfinite(m.llf) and (best is None or m.llf > best.llf + 1e-6):
            best = m
    return best


rows, cor = [], []
for s in SENSORS:
    d = load_ws(s)
    d["la"] = np.log10(d.lake.map(area))
    d["la"] -= d.groupby("lake").la.first().mean()
    lo, hi = d.groupby("lake").la.first().min(), d.groupby("lake").la.first().max()
    cor.append(dict(sensor=s, lake="all", r=d[["ppt_7d", "wppt_7d"]].corr().iloc[0, 1]))
    for lk, g in d.groupby("lake"):
        cor.append(dict(sensor=s, lake=lk, r=g[["ppt_7d", "wppt_7d"]].corr().iloc[0, 1]))
    for y in ["lturb", "lsec"]:
        for src, r7, r1 in [("station", "rain7", "rain1"), ("watershed", "wrain7", "wrain1")]:
            base = f"{r7} + {r1} + sin_m + cos_m + tmean_c + year_c"
            m = fit(f"{y} ~ {base} + mine10", d)
            mi = fit(f"{y} ~ {base.replace(r7, r7 + '*mine10')}", d)
            ms = fit(f"{y} ~ {base.replace(r7, r7 + '*la')}", d, re=f"1+{r7}")
            msm = fit(f"{y} ~ {base.replace(r7, r7 + '*la + ' + r7 + '*mine10')}", d, re=f"1+{r7}")
            rows.append(dict(
                sensor=s, response=y, rain=src,
                rain_effect_dry_to_50mm_pct=pct(m.params[r7], K50),
                rain_ci_lo=pct(m.params[r7] - 1.96 * m.bse[r7], K50),
                rain_ci_hi=pct(m.params[r7] + 1.96 * m.bse[r7], K50),
                rain_p=m.pvalues[r7],
                mining_pct_per10=pct(m.params["mine10"]), mining_p_t9=t_p(m.params["mine10"], m.bse["mine10"]),
                rainXmining_p_t9=t_p(mi.params[f"{r7}:mine10"], mi.bse[f"{r7}:mine10"]),
                rainXsize_p_t9=t_p(ms.params[f"{r7}:la"], ms.bse[f"{r7}:la"]),
                rain_smallest_ws_pct=pct(ms.params[r7] + ms.params[f"{r7}:la"] * lo, K50),
                rain_largest_ws_pct=pct(ms.params[r7] + ms.params[f"{r7}:la"] * hi, K50),
                rainXmining_given_size_p_t8=t_p(msm.params[f"{r7}:mine10"], msm.bse[f"{r7}:mine10"], 8),
                ML_loglik=ml(f"{y} ~ {base} + mine10", d).llf))
W = pd.DataFrame(rows)
W.to_csv(f"{RES}/watershed_vs_station_rain.csv", index=False)
pd.DataFrame(cor).to_csv(f"{RES}/watershed_station_rain_correlation.csv", index=False)
print(W.round(3).to_string(index=False))
print(pd.DataFrame(cor).round(2).to_string(index=False))
