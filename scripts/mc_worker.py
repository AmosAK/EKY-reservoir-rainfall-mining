"""Worker for 13_retrieval_uncertainty.py (kept in its own module so multiprocessing can import it)."""
import warnings

import numpy as np

import common as cm

warnings.filterwarnings("ignore")
F_MAIN = "{y} ~ rain7 + rain1 + sin_m + cos_m + tmean_c + year_c + mine10"
F_INT = "{y} ~ rain7*mine10 + rain1 + sin_m + cos_m + tmean_c + year_c"
VAR = {"lturb": "turb", "lsec": "secchi"}
Z = 1.2815516  # standard normal 90th percentile
D = None


def job(args):
    """One Monte Carlo draw: perturb every retrieval within its 10th-90th percentile interval and refit."""
    global D
    scen, k = args
    if D is None:
        D = {s: cm.load(s) for s in cm.SENSORS}
    rng = np.random.default_rng([20261222, k, 0 if scen == "independent" else 1])
    out = []
    for s, d0 in D.items():
        for y, v in VAR.items():
            d = d0.copy()
            if scen != "observed":
                lp = np.log10(d[v])
                lo = (lp - np.log10(d[v + "_p10"])) / Z
                hi = (np.log10(d[v + "_p90"]) - lp) / Z
                z = rng.standard_normal(len(d))
                e = np.where(z < 0, z * lo, z * hi)  # split normal on the log scale
                if scen.endswith("bias"):
                    sdb = float(np.median((lo + hi) / 2))
                    lakes = sorted(d.lake.unique())
                    e = e + d.lake.map(dict(zip(lakes, rng.normal(0, sdb, len(lakes))))).values
                d[y] = lp + e
            for mod, f in [("main", F_MAIN), ("interaction", F_INT)]:
                try:
                    m = cm.fit(f.format(y=y), d)
                except Exception:
                    continue
                for t in (["rain7", "mine10"] if mod == "main" else ["rain7:mine10"]):
                    out.append(dict(scenario=scen, draw=k, sensor=s, response=y, model=mod, term=t,
                                    coef=m.params[t], se=m.bse[t], converged=bool(m.converged)))
    return out
