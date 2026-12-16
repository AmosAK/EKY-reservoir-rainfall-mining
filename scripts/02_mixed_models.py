"""Mixed-effects models: Table 2 (mining level), Table 3 (rain coefficients),
Table 5 (shared vs lake-specific trends) and Table 7 (minimum detectable effects).

All models: log10 response, reservoir random intercept (plus random slope where
stated), station variance component, 11 reservoirs (Cave Run excluded: too few
in-domain Sentinel-2 dates). Mining terms are tested with a t distribution on
9 df (11 reservoirs - 2); rain terms use the large-sample normal approximation.
"""
import numpy as np
import pandas as pd

from common import BASE, RES, RESP, SENSORS, fit, load, mining, mining_term, pct

M = mining()
K50 = np.log1p(50)  # a dry week -> a 50 mm week, on the log(1+P7) scale
D = {s: load(s) for s in SENSORS}
for s, d in D.items():
    print(s, "obs", len(d), "stations", d.station.nunique(), "reservoirs", d.lake.nunique())

# ---------------- Table 2 (+ supplementary variants): mining level ----------------
rows = []
for s, d0 in D.items():
    for metric in ["ws_surface", "ws_all", "ws_active", "ws_recent", "ws_surface_KYonly", "sky_ever", "sky_recent", "buf10_surface"]:
        for excl in ["none", "Fishtrap"]:
            d = d0[d0.lake != excl].copy()
            d["mine10"] = d.lake.map(M[metric]) / 10
            df = d.lake.nunique() - 2
            for y in RESP:
                m = fit(f"{y} ~ {BASE} + mine10", d)
                r = mining_term(m, "mine10", df=df)
                rows.append(dict(sensor=s, metric=metric, excluded=excl, response=y, n=len(d),
                                 lakes=d.lake.nunique(), df=df, **r))
T2 = pd.DataFrame(rows)
T2.to_csv(f"{RES}/table2_mining_level_models.csv", index=False)
show = T2[(T2.excluded == "none") & T2.response.isin(["lturb", "lsec"])]
show = show.assign(cell=show.apply(lambda r: f"{r.estimate_pct:+.0f} ({r.ci_lo:+.0f} to {r.ci_hi:+.0f}); {r.p_t:.2f}", axis=1))
print(show.pivot_table(index="metric", columns=["sensor", "response"], values="cell", aggfunc="first").to_string())

# ---------------- Table 3: rain model coefficients (shared trend) ----------------
rows, pred = [], []
for s, d in D.items():
    for y in RESP:
        m = fit(f"{y} ~ rain7*mine10 + rain1 + sin_m + cos_m + tmean_c + year_c", d)
        for t in ["rain7", "mine10", "rain7:mine10", "rain1"]:
            rows.append(dict(sensor=s, response=y, term=t, coef=m.params[t], se=m.bse[t], p_normal=m.pvalues[t],
                             n=len(d)))
        for mp in [0, 2, 20]:
            b = m.params["rain7"] + m.params["rain7:mine10"] * mp / 10
            pred.append(dict(sensor=s, response=y, mining_pct=mp, change_dry_to_50mm_pct=pct(b, K50)))
        # main-effect rain model (no interaction): the headline rain effect
        m2 = fit(f"{y} ~ {BASE} + mine10", d)
        pred.append(dict(sensor=s, response=y, mining_pct="main effect", change_dry_to_50mm_pct=pct(m2.params["rain7"], K50),
                         p_normal=m2.pvalues["rain7"]))
T3 = pd.DataFrame(rows)
T3.to_csv(f"{RES}/table3_rain_models.csv", index=False)
P = pd.DataFrame(pred)
P.to_csv(f"{RES}/rain_effect_predictions.csv", index=False)
print(T3.round(4).to_string(index=False))
print(P.round(3).to_string(index=False))

# ---------------- Table 5: shared vs lake-specific trends ----------------
rows = []
for s, d0 in D.items():
    for per, d in [("2017-2026", d0), ("2017-2025", d0[d0.img_date.dt.year <= 2025])]:
        for y in RESP:
            for slope in [False, True]:
                m = fit(f"{y} ~ rain7*mine10 + rain1 + sin_m + cos_m + tmean_c + year_c*mine10", d,
                        re="1+year_c" if slope else "1")
                for t in ["rain7", "rain7:mine10", "year_c", "year_c:mine10", "mine10"]:
                    rows.append(dict(sensor=s, period=per, response=y, lake_specific_trend=slope, term=t,
                                     coef=m.params[t], se=m.bse[t], p_normal=m.pvalues[t], n=len(d)))
T5 = pd.DataFrame(rows)
T5.to_csv(f"{RES}/table5_trend_structure.csv", index=False)
print(T5.pivot_table(index=["response", "term"], columns=["sensor", "period", "lake_specific_trend"],
                     values="p_normal").round(3).to_string())

# overall trend (year_c) as % per year
tr = T5[T5.term == "year_c"].assign(pct_per_year=lambda x: pct(x.coef))
tr.to_csv(f"{RES}/overall_trend_terms.csv", index=False)
print(tr[["sensor", "period", "response", "lake_specific_trend", "pct_per_year", "p_normal"]].round(3).to_string(index=False))

# ---------------- Table 7: minimum detectable effects ----------------
rows = []
for s, d in D.items():
    for y in RESP:
        for name, term, f, re, k in [
            ("Mining level", "mine10", f"{y} ~ {BASE} + mine10", "1", 1.0),
            ("Rain x mining", "rain7:mine10", f"{y} ~ {BASE} + rain7*mine10", "1+rain7", K50),
            ("Year x mining", "year_c:mine10", f"{y} ~ {BASE} + year_c*mine10", "1+year_c", 1.0),
        ]:
            m = fit(f, d, re=re)
            r = mining_term(m, term, k=k)
            rows.append(dict(sensor=s, response=y, effect=name, random_effects=re, **r))
T7 = pd.DataFrame(rows)
T7.to_csv(f"{RES}/table7_power_mde.csv", index=False)
print(T7[["sensor", "response", "effect", "estimate_pct", "ci_lo", "ci_hi", "p_t", "MDE_pct"]].round(2).to_string(index=False))

# ---------------- Table 5 note: shared-trend year x mining with the 10 km buffer metric ----------------
rows = []
for s, d0 in D.items():
    d = d0.copy()
    d["mine10"] = d.lake.map(M["buf10_surface"]) / 10
    for y in RESP:
        for slope in [False, True]:
            m = fit(f"{y} ~ rain7*mine10 + rain1 + sin_m + cos_m + tmean_c + year_c*mine10", d,
                    re="1+year_c" if slope else "1")
            rows.append(dict(sensor=s, metric="buf10_surface", response=y, lake_specific_trend=slope,
                             coef=m.params["year_c:mine10"], p_normal=m.pvalues["year_c:mine10"]))
B = pd.DataFrame(rows)
B.to_csv(f"{RES}/trend_interaction_buffer.csv", index=False)
print(B.round(4).to_string(index=False))
