"""Section 2.7 / 3.8: mining-level models with SkyTruth mine land weighted by distance to the stations.

Input: data/eky_distance_weighted_mining.csv (provenance/distance_weighting.py).
Output: results/distance_weighted_mining_models.csv
"""
import pandas as pd

from common import DATA, RES, SENSORS, BASE, fit, load, mining_term

DW = pd.read_csv(f"{DATA}/eky_distance_weighted_mining.csv").set_index("lake")
rows = []
for s in SENSORS:
    d0 = load(s)
    for metric in ["unweighted_pct", "idw_pct", "exp5km_pct", "exp10km_pct"]:
        d = d0.copy()
        d["mine10"] = d.lake.map(DW[metric]) / 10
        for y in ["lturb", "lsec"]:
            r = mining_term(fit(f"{y} ~ {BASE} + mine10", d), "mine10")
            rows.append(dict(sensor=s, metric=metric, response=y,
                             **{k: r[k] for k in ("estimate_pct", "ci_lo", "ci_hi", "p_t")}))
R = pd.DataFrame(rows)
R.to_csv(f"{RES}/distance_weighted_mining_models.csv", index=False)
print(R.round(3).to_string(index=False))
