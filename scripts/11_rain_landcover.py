"""Does the rainfall effect depend on land cover? (reviewer request)

- results/table_landcover_by_watershed.csv : land-cover shares (% of watershed) per reservoir, NLCD 2021.
- results/rain_effect_by_reservoir.csv     : rainfall effect fitted separately for each reservoir
                                              (dry week -> 50 mm week, % change), Sentinel-2 and Landsat 8/9.
- results/rain_x_landcover.csv             : rain7 x land-cover interactions in the mixed model
                                              (random rain slope by reservoir; t on 9 df), per 10 points of cover,
                                              with the predicted rain effect at the lowest and highest share observed.
- results/rain_effect_vs_landcover_spearman.csv : Spearman rho between per-reservoir rain effects and cover shares.
- results/rain_x_watershed_size.csv       : rain7 x log10(watershed area), alone (t, 9 df) and together with mining or
                                              shrub/herbaceous cover (t, 8 df).
"""
import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import spearmanr

from common import DATA, RES, RESP, fit, load, pct, t_p

K50 = np.log1p(50)
LC = ["forest_pct", "developed_pct", "barren_pct", "shrub_herbaceous_pct", "agriculture_pct"]
lc = pd.read_csv(f"{DATA}/eky_watershed_landcover.csv")
lc = lc[lc.year == 2021].set_index("lake")[LC + ["water_wetland_pct"]]
mine = pd.read_csv(f"{DATA}/eky_watershed_mining.csv").set_index("lake").surface_pct
tab = lc.copy()
tab.insert(0, "surface_mining_pct", mine)
tab.round(1).to_csv(f"{RES}/table_landcover_by_watershed.csv")
print(tab.round(1).to_string())

D = {s: load(s) for s in ["Sentinel-2", "Landsat 8/9"]}

# per-reservoir rain effects
rows = []
for s, d in D.items():
    for lake, g in d.groupby("lake"):
        for y in RESP:
            try:
                m = smf.mixedlm(f"{y} ~ rain7 + rain1 + sin_m + cos_m + tmean_c + year_c", g,
                                groups=g["station"]).fit(reml=True)
                b, se = m.params["rain7"], m.bse["rain7"]
            except Exception:
                b = se = np.nan
            rows.append(dict(sensor=s, lake=lake, response=y, n=len(g), coef=b, se=se,
                             change_dry_to_50mm_pct=pct(b, K50),
                             ci_lo=pct(b - 1.96 * se, K50), ci_hi=pct(b + 1.96 * se, K50)))
R = pd.DataFrame(rows)
R.to_csv(f"{RES}/rain_effect_by_reservoir.csv", index=False)
print(R[R.sensor == "Sentinel-2"].pivot(index="lake", columns="response", values="change_dry_to_50mm_pct").round(1))

# Spearman: per-reservoir rain effect vs land cover and mining
sp = []
for s in D:
    for y in RESP:
        e = R[(R.sensor == s) & (R.response == y)].set_index("lake").change_dry_to_50mm_pct
        for v in ["surface_mining_pct"] + LC:
            x = tab.loc[e.index, v]
            r, p = spearmanr(x, e)
            sp.append(dict(sensor=s, response=y, cover=v, rho=r, p=p, n=len(e)))
SP = pd.DataFrame(sp)
SP.to_csv(f"{RES}/rain_effect_vs_landcover_spearman.csv", index=False)

# mixed-model interactions, one cover class at a time (per 10 points), random rain slope
rows = []
for s, d in D.items():
    for v in LC:
        d = d.assign(cov10=d.lake.map(tab[v]) / 10)
        lo, hi = d.groupby("lake").cov10.first().min(), d.groupby("lake").cov10.first().max()
        for y in RESP:
            m = fit(f"{y} ~ rain7*cov10 + rain1 + sin_m + cos_m + tmean_c + year_c", d, re="1+rain7")
            b, bi, se = m.params["rain7"], m.params["rain7:cov10"], m.bse["rain7:cov10"]
            rows.append(dict(sensor=s, response=y, cover=v, interaction_coef=bi, se=se,
                             p_t9=t_p(bi, se), p_normal=m.pvalues["rain7:cov10"],
                             cover_low_pct=10 * lo, cover_high_pct=10 * hi,
                             rain_effect_at_low_pct=pct(b + bi * lo, K50),
                             rain_effect_at_high_pct=pct(b + bi * hi, K50)))
X = pd.DataFrame(rows)
X.to_csv(f"{RES}/rain_x_landcover.csv", index=False)
print(X.round(3).to_string(index=False))
print(SP.round(3).to_string(index=False))

# ---------- watershed size ----------
a=pd.read_csv(f"{DATA}/eky_watershed_check.csv").set_index("lake").area_km2
lc=pd.read_csv(f"{RES}/table_landcover_by_watershed.csv").set_index("lake")
rows=[]
for s in ["Sentinel-2","Landsat 8/9"]:
    d=load(s); d["la"]=np.log10(d.lake.map(a)); d["la"]-=d.groupby("lake").la.first().mean()
    d["sh10"]=d.lake.map(lc.shrub_herbaceous_pct)/10
    for y in ["lturb","lsec"]:
        for name,f,terms in [("size","rain7*la","rain7:la"),("mining+size","rain7*mine10 + rain7*la","rain7:mine10 rain7:la"),
                             ("shrub+size","rain7*sh10 + rain7*la","rain7:sh10 rain7:la")]:
            m=fit(f"{y} ~ {f} + rain1 + sin_m + cos_m + tmean_c + year_c", d, re="1+rain7")
            df=9 if name=="size" else 8
            for t in terms.split():
                rows.append(dict(sensor=s,response=y,model=name,term=t,coef=m.params[t],p_t=t_p(m.params[t],m.bse[t],df)))
            if name=="size":
                lo,hi=d.groupby("lake").la.first().min(),d.groupby("lake").la.first().max()
                rows.append(dict(sensor=s,response=y,model=name,term="rain effect small->large watershed",
                                 coef=pct(m.params["rain7"]+m.params["rain7:la"]*lo,K50),p_t=pct(m.params["rain7"]+m.params["rain7:la"]*hi,K50)))
X=pd.DataFrame(rows); X.to_csv(f"{RES}/rain_x_watershed_size.csv",index=False); print(X.round(3).to_string(index=False))
