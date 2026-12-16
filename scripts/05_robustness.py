"""Robustness checks: Table 8 (cloud cover) and Table S5 (leave-one-reservoir-out,
two-stage test, morphology covariates, alternative inference for rainfall), plus
serial correlation and longer antecedent windows."""
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf

from common import BASE, DATA, RES, SENSORS, fit, load, mining_term, pct, t_p

K50 = np.log1p(50)
D = {s: load(s) for s in SENSORS}
morph = pd.read_csv(f"{DATA}/eky_reservoir_morphology_NID.csv").set_index("lake")
morph["log_surface_area"] = np.log10(morph.surface_area_km2)
morph["log_mean_depth"] = np.log10(morph.mean_depth_m)
morph["log_watershed_area"] = np.log10(morph.streamstats_watershed_km2)
morph["log_storage_per_area"] = np.log10(morph.normal_storage_1e6m3 / morph.streamstats_watershed_km2)

# ---------------- Table 8: scene cloud limit ----------------
rows = []
for s, d0 in D.items():
    for thr in [80, 50, 20]:
        d = d0[d0.cloud_pct < thr]
        for y in ["lturb", "lsec"]:
            m = fit(f"{y} ~ {BASE} + mine10", d)
            rows.append(dict(sensor=s, cloud_max=thr, response=y, n=len(d),
                             rain7_pct=pct(m.params["rain7"], K50), rain7_p=m.pvalues["rain7"],
                             **{f"mining_{k}": v for k, v in mining_term(m, "mine10").items()}))
T8 = pd.DataFrame(rows)
T8.to_csv(f"{RES}/table8_cloud_sensitivity.csv", index=False)
print(T8[["sensor", "cloud_max", "response", "n", "rain7_pct", "rain7_p", "mining_estimate_pct", "mining_p_t"]].round(3).to_string(index=False))

# ---------------- Table S5 A: leave one reservoir out ----------------
rows = []
for s, d0 in D.items():
    for drop in ["none"] + sorted(d0.lake.unique()):
        d = d0[d0.lake != drop]
        df = d.lake.nunique() - 2
        for y in ["lturb", "lsec"]:
            m = fit(f"{y} ~ {BASE} + mine10", d)
            rows.append(dict(sensor=s, dropped=drop, response=y, df=df, **mining_term(m, "mine10", df=df)))
A = pd.DataFrame(rows)
A.to_csv(f"{RES}/tableS2A_leave_one_reservoir_out.csv", index=False)

# ---------------- Table S5 B: two-stage test on adjusted reservoir means ----------------
rows = []
for s, d0 in D.items():
    for y in ["lturb", "lsec"]:
        m0 = fit(f"{y} ~ {BASE}", d0)
        # adjusted reservoir mean = mean of (observed - fixed-effect prediction) at each reservoir
        lm = d0.assign(res=d0[y] - m0.predict(d0)).groupby("lake").res.mean().rename("adj")
        L = pd.DataFrame({"adj": lm, "mine10": d0.groupby("lake").mine10.first()})
        for drop in ["none", "Smoky Valley"]:
            LL = L.drop(index=drop, errors="ignore")
            o = smf.ols("adj ~ mine10", LL).fit()
            rows.append(dict(sensor=s, response=y, dropped=drop, lakes=len(LL),
                             estimate_pct=pct(o.params["mine10"]), p=o.pvalues["mine10"]))
B = pd.DataFrame(rows)
B.to_csv(f"{RES}/tableS2B_two_stage.csv", index=False)
print(B.round(3).to_string(index=False))

# ---------------- Table S5 C: morphology covariates ----------------
rows = []
for s, d0 in D.items():
    for cov in ["log_surface_area", "log_mean_depth", "log_watershed_area", "log_storage_per_area"]:
        d = d0.assign(cov=d0.lake.map(morph[cov]))
        for y in ["lturb", "lsec"]:
            m = fit(f"{y} ~ {BASE} + mine10 + cov", d)
            rows.append(dict(sensor=s, covariate=cov, response=y, **mining_term(m, "mine10", df=8)))
Cm = pd.DataFrame(rows)
Cm.to_csv(f"{RES}/tableS2C_morphology.csv", index=False)
print(Cm[["sensor", "covariate", "response", "estimate_pct", "p_t"]].round(3).to_string(index=False))

# ---------------- Table S5 D: rainfall under alternative inference (both sensors) ----------------
rows = []
for s, d in D.items():
    for y in ["lturb", "lsec"]:
        mm = fit(f"{y} ~ {BASE} + mine10", d)
        rows.append(dict(sensor=s, response=y, model="mixed model", n=len(d), p=mm.pvalues["rain7"]))
        fe = smf.ols(f"{y} ~ {BASE} + C(lake)", d).fit(cov_type="cluster", cov_kwds={"groups": d.lake.astype("category").cat.codes})
        rows.append(dict(sensor=s, response=y, model="reservoir FE, SE clustered by reservoir", n=len(d),
                         p=fe.pvalues["rain7"], p_t10=t_p(fe.params["rain7"], fe.bse["rain7"], d.lake.nunique() - 1)))
        # thin: first image per station in each 10-day block
        th = d.sort_values("img_date").assign(blk=lambda x: (x.img_date - pd.Timestamp("2017-01-01")).dt.days // 10)
        th = th.drop_duplicates(["station", "blk"])
        mt = fit(f"{y} ~ {BASE} + mine10", th)
        rows.append(dict(sensor=s, response=y, model="thinned, 1 image per station per 10 days", n=len(th),
                         p=mt.pvalues["rain7"]))
        for w in ["rain14", "rain30"]:
            mw = fit(f"{y} ~ {w} + rain1 + sin_m + cos_m + tmean_c + year_c + mine10", d)
            rows.append(dict(sensor=s, response=y, model=f"{w.replace('rain', '')}-day antecedent rain", n=len(d),
                             p=mw.pvalues[w], coef=mw.params[w]))
        if y == "lturb":
            # lag-1 residual correlation between images <= 10 days apart at a station
            r = d.assign(res=d[y] - mm.fittedvalues).sort_values(["station", "img_date"])
            r["prev"] = r.groupby("station").res.shift()
            r["gap"] = r.groupby("station").img_date.diff().dt.days
            q = r[r.gap <= 10]
            rows.append(dict(sensor=s, response=y, model="lag-1 residual correlation (<= 10 days)", n=len(q),
                             coef=np.corrcoef(q.res, q.prev)[0, 1]))
Dd = pd.DataFrame(rows)
Dd.to_csv(f"{RES}/tableS2E_rain_inference.csv", index=False)
print(Dd.round(4).to_string(index=False))

# summary of A
for s in SENSORS:
    for y in ["lturb", "lsec"]:
        a = A[(A.sensor == s) & (A.response == y)]
        o = a[~a.dropped.isin(["none", "Smoky Valley"])]
        sv = a[a.dropped == "Smoky Valley"].iloc[0]
        print(s, y, "range excl SV:", round(o.estimate_pct.min(), 1), round(o.estimate_pct.max(), 1),
              "p", round(o.p_t.min(), 3), round(o.p_t.max(), 3), "| SV dropped", round(sv.estimate_pct, 1), round(sv.p_t, 3))
