"""Additional checks requested in co-author review (written to results/check_*.csv):
A. drop Martins Fork (Cranks Creek is nested inside its watershed); drop Cranks Creek
B. seasonal Mann-Kendall without 2026
C. in-domain share per reservoir vs mining
D. t(9) p-values for every mining term in Tables 3 and 5 (and lake-specific rain x mining)
E. reservoir-cluster bootstrap 95% CIs for Table 4, and the tie-at-zero check
F. between-reservoir SD of median turbidity, three ways
G. Benjamini-Hochberg across the eight Table 9 within-reservoir tests
H. Cranks Creek in-domain share by year versus previous-year active mine land
"""
import numpy as np
import pandas as pd
import pymannkendall as mk
from scipy.stats import spearmanr

from common import BASE, LESS, MORE, RES, RESP, SENSORS, fit, load, mining, mining_term, pct, t_p

M = mining()
D = {s: load(s) for s in SENSORS}
K50 = np.log1p(50)

# ---------- A: nesting sensitivity ----------
rows = []
for s, d0 in D.items():
    for drop in ["Martins Fork", "Cranks Creek"]:
        d = d0[d0.lake != drop].copy()
        df = d.lake.nunique() - 2
        for metric in ["ws_surface", "sky_ever"]:
            d["mine10"] = d.lake.map(M[metric]) / 10
            for y in RESP:
                m = fit(f"{y} ~ {BASE} + mine10", d)
                rows.append(dict(sensor=s, dropped=drop, metric=metric, response=y, term="mining level", df=df,
                                 **mining_term(m, "mine10", df=df)))
        d["mine10"] = d.lake.map(M["ws_surface"]) / 10
        for y in RESP:
            m = fit(f"{y} ~ rain7*mine10 + rain1 + sin_m + cos_m + tmean_c + year_c*mine10", d)
            for t in ["rain7:mine10", "year_c:mine10"]:
                rows.append(dict(sensor=s, dropped=drop, metric="ws_surface", response=y, term=t + " (shared trend)",
                                 df=df, estimate_log=m.params[t], p_t=t_p(m.params[t], m.bse[t], df),
                                 p_normal=m.pvalues[t]))
A = pd.DataFrame(rows)
A.to_csv(f"{RES}/check_A_nesting.csv", index=False)
print(A[["sensor", "dropped", "metric", "response", "term", "estimate_pct", "ci_lo", "ci_hi", "p_t", "p_normal"]].round(3).to_string(index=False))

# ---------- B: Mann-Kendall without 2026 ----------
old = pd.read_csv(f"{RES}/table6_mann_kendall.csv")
rows = []
for sen in SENSORS:
    for v, name in [("turb", "Turbidity"), ("secchi", "Secchi depth")]:
        d = load(sen, all_lakes=True, require_all=False)
        d = d[(d.img_date >= "2017-04-01") & (d.img_date < "2026-01-01") & d[v + "_in_domain"]].copy()
        d["lv"] = np.log10(d[v])
        d["m"] = d.img_date.dt.to_period("M")
        for lk, g in d.groupby("lake"):
            s_ = g.groupby("m").lv.median().reindex(pd.period_range("2017-04", "2025-12", freq="M"))
            nmon, nyr = int(s_.notna().sum()), g.img_date.dt.year.nunique()
            if nmon < 24 or nyr < 6:
                continue
            r = mk.seasonal_test(s_.values, period=12)
            rows.append(dict(sensor=sen, param=name, lake=lk, p_no2026=r.p, sen_pct_yr_no2026=100 * (10 ** r.slope - 1)))
B = pd.DataFrame(rows)


def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); n = len(p); q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)


for sen in B.sensor.unique():
    k = B.sensor == sen
    B.loc[k, "p_BH_no2026"] = bh(B.loc[k, "p_no2026"])
B = old.merge(B, on=["sensor", "param", "lake"], how="left")
B.to_csv(f"{RES}/check_B_mann_kendall_no2026.csv", index=False)
print(B[(B.p_BH < 0.05) | (B.p_BH_no2026 < 0.05)][["sensor", "param", "lake", "sen_pct_yr", "p_BH", "sen_pct_yr_no2026", "p_BH_no2026"]].round(4).to_string(index=False))

# ---------- C: in-domain share ----------
rows = []
for s in SENSORS:
    d = load(s, all_lakes=True, require_all=False)
    for lk, g in d.groupby("lake"):
        rows.append(dict(sensor=s, lake=lk, n_all=len(g), turb_in_pct=100 * g.turb_in_domain.mean(),
                         secchi_in_pct=100 * g.secchi_in_domain.mean(),
                         both_in_pct=100 * (g.turb_in_domain & g.secchi_in_domain).mean()))
C = pd.DataFrame(rows)
C["mine_pct"] = C.lake.map(M["ws_surface"])
C.to_csv(f"{RES}/check_C_in_domain_share.csv", index=False)
print(C.round(1).to_string(index=False))
for s in SENSORS:
    z = C[(C.sensor == s) & (C.lake != "Cave Run")]
    print(s, "rho in-domain vs mining (11 modelled):", spearmanr(z.mine_pct, z.both_in_pct))

# ---------- D: t(9) p-values for mining terms ----------
t3 = pd.read_csv(f"{RES}/table3_rain_models.csv")
t3["p_t9"] = np.where(t3.term.isin(["mine10", "rain7:mine10"]), t_p(t3.coef, t3.se), np.nan)
t5 = pd.read_csv(f"{RES}/table5_trend_structure.csv")
t5["p_t9"] = np.where(t5.term.isin(["mine10", "rain7:mine10", "year_c:mine10"]), t_p(t5.coef, t5.se), np.nan)
t3.to_csv(f"{RES}/check_D_table3_t9.csv", index=False)
t5.to_csv(f"{RES}/check_D_table5_t9.csv", index=False)
print(t3.round(4).to_string(index=False))
print(t5[t5.p_t9.notna()].pivot_table(index=["response", "term"], columns=["sensor", "period", "lake_specific_trend"], values="p_t9").round(3).to_string())
# rain x mining with a random rain slope (lake-specific rain response), t(9)
rows = []
for s, d in D.items():
    for y in RESP:
        m = fit(f"{y} ~ rain7*mine10 + rain1 + sin_m + cos_m + tmean_c + year_c", d, re="1+rain7")
        rows.append(dict(sensor=s, response=y, coef=m.params["rain7:mine10"], se=m.bse["rain7:mine10"],
                         p_t9=t_p(m.params["rain7:mine10"], m.bse["rain7:mine10"]), p_normal=m.pvalues["rain7:mine10"]))
Dr = pd.DataFrame(rows)
Dr.to_csv(f"{RES}/check_D_rain_x_mining_random_slope.csv", index=False)
print(Dr.round(4).to_string(index=False))

# ---------- E: Table 4 bootstrap ----------
rng = np.random.default_rng(2026)
d = load("Sentinel-2")
d["anom"] = d.lturb - d.groupby(["lake", d.img_date.dt.month]).lturb.transform("median")
d["lag"] = np.where(d.ppt_0d >= 25, 0, d.days_since_25mm)
d["cls"] = np.where(d.lake.isin(MORE), "More", np.where(d.lake.isin(LESS), "Less", "mid"))
e = d[(d.lag <= 30) & (d.cls != "mid")].copy()
e["bin"] = pd.cut(e.lag, [-1, 3, 7, 14, 30], labels=["0-3", "4-7", "8-14", "15-30"])
rows = []
for (c, b), g in e.groupby(["cls", "bin"], observed=True):
    lakes = g.lake.unique()
    by = {lk: g[g.lake == lk].anom.values for lk in lakes}
    bs_l, bs_o = [], []
    for _ in range(4000):
        pick = rng.choice(lakes, len(lakes))
        bs_l.append(np.median(np.concatenate([by[k] for k in pick])))
        bs_o.append(np.median(rng.choice(g.anom.values, len(g))))
    rows.append(dict(cls=c, bin=b, n=len(g), lakes=len(lakes), median_pct=pct(np.median(g.anom)),
                     mean_pct=pct(g.anom.mean()), exact_zero_share=(g.anom == 0).mean(),
                     ci_obs_lo=pct(np.percentile(bs_o, 2.5)), ci_obs_hi=pct(np.percentile(bs_o, 97.5)),
                     ci_res_lo=pct(np.percentile(bs_l, 2.5)), ci_res_hi=pct(np.percentile(bs_l, 97.5))))
E = pd.DataFrame(rows)
# difference More - Less at 0-3 d, reservoir-cluster bootstrap
g3 = e[e.bin == "0-3"]
bym = {lk: g3[g3.lake == lk].anom.values for lk in g3[g3.cls == "More"].lake.unique()}
byl = {lk: g3[g3.lake == lk].anom.values for lk in g3[g3.cls == "Less"].lake.unique()}
diff = []
for _ in range(4000):
    a = np.median(np.concatenate([bym[k] for k in rng.choice(list(bym), len(bym))]))
    b = np.median(np.concatenate([byl[k] for k in rng.choice(list(byl), len(byl))]))
    diff.append(a - b)
diff = np.array(diff)
print("0-3 d More-Less (log10):", np.percentile(diff, [2.5, 50, 97.5]), "share>=0:", (diff >= 0).mean())
E.to_csv(f"{RES}/check_E_table4_bootstrap.csv", index=False)
print(E.round(3).to_string(index=False))

# ---------- F: between-reservoir SD ----------
d = D["Sentinel-2"]
for lab, z in [("all seasons", d), ("May-Oct", d[d.img_date.dt.month.between(5, 10)])]:
    med = z.groupby("lake").lturb.median()
    print("SD of median log10 turbidity,", lab, ":", round(med.std(), 4), "->", round(pct(med.std()), 1), "%")
m0 = fit(f"lturb ~ {BASE}", d)
print("random-intercept SD:", np.sqrt(m0.cov_re.iloc[0, 0]), pct(np.sqrt(m0.cov_re.iloc[0, 0])))

# ---------- G: BH on Table 9 ----------
t9 = pd.read_csv(f"{RES}/table9_active_mining_within.csv")
t9 = t9[t9.model.str.startswith("reservoir FE")].copy()
t9["p_BH"] = bh(t9.p_t_clusters)
t9.to_csv(f"{RES}/check_G_table9_BH.csv", index=False)
print(t9[["sensor", "lag", "response", "pct_per_point", "p_t_clusters", "p_BH"]].round(3).to_string(index=False))

# ---------- H: Cranks Creek in-domain share by year vs active mine land ----------
import os
from common import DATA
sk = pd.read_csv(os.path.join(DATA, "eky_skytruth_mining_by_year.csv"))
sk = sk[sk.lake == "Cranks Creek"].set_index("year").mined_pct
rows = []
for s in SENSORS:
    d = load(s, all_lakes=True, require_all=False)
    d = d[d.lake == "Cranks Creek"]
    g = (d.turb_in_domain & d.secchi_in_domain).groupby(d.img_date.dt.year).agg(["mean", "size"])
    for y, r in g.iterrows():
        rows.append(dict(sensor=s, year=y, n=int(r["size"]), in_domain_pct=100 * r["mean"],
                         active_prev_year_pct=sk.get(y - 1, np.nan)))
H = pd.DataFrame(rows)
H.to_csv(f"{RES}/check_H_cranks_in_domain_by_year.csv", index=False)
for s in SENSORS:
    z = H[(H.sensor == s)].dropna()
    print(s, "Cranks Creek: rho(in-domain share, previous-year active mine land) =", spearmanr(z.in_domain_pct, z.active_prev_year_pct))
