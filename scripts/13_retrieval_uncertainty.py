"""Section 2.6 / 3.7, Table 11 (rows 3-4): propagating retrieval uncertainty.

200 Monte Carlo draws per scenario from each retrieval's 10th-90th percentile prediction interval (split normal on
the log10 scale), with and without a shared error for each reservoir, combined with Rubin's rules.
Takes about 20 minutes on two cores.
Output: results/retrieval_uncertainty_draws.csv, results/retrieval_uncertainty_mc.csv
"""
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy.stats import norm
from scipy.stats import t as tdist

import mc_worker
from common import RES

NDRAW, K50 = 200, np.log1p(50)


def pv(z, df):
    return 2 * (1 - (norm.cdf(abs(z)) if np.isinf(df) else tdist.cdf(abs(z), df)))


if __name__ == "__main__":
    tasks = [("observed", 0)] + [(sc, k) for k in range(1, NDRAW + 1) for sc in ["independent", "independent+reservoir_bias"]]
    rows = []
    with Pool(2) as pool:
        for r in pool.imap_unordered(mc_worker.job, tasks, chunksize=4):
            rows += r
    R = pd.DataFrame(rows)
    R.to_csv(f"{RES}/retrieval_uncertainty_draws.csv", index=False)
    obs = R[R.scenario == "observed"].set_index(["sensor", "response", "model", "term"])
    out = []
    for (sc, s, y, mod, t), g in R[R.scenario != "observed"].groupby(["scenario", "sensor", "response", "model", "term"]):
        M = len(g)
        qbar, W, B = g.coef.mean(), (g.se ** 2).mean(), g.coef.var(ddof=1)
        se = np.sqrt(W + (1 + 1 / M) * B)  # Rubin's rules
        df = np.inf if t == "rain7" else 9
        k = K50 if t.startswith("rain7") else 1.0
        q = 1.96 if t == "rain7" else tdist.ppf(0.975, 9)
        o = obs.loc[(s, y, mod, t)]
        pct = lambda v: 100 * (10 ** (v * k) - 1)
        out.append(dict(scenario=sc, sensor=s, response=y, term=t, draws=M,
                        obs_pct=pct(o.coef), obs_p=pv(o.coef / o.se, df),
                        mc_pct=pct(qbar), mc_ci_lo=pct(qbar - q * se), mc_ci_hi=pct(qbar + q * se),
                        mc_p=pv(qbar / se, df), se_inflation=se / o.se,
                        share_same_sign=(np.sign(g.coef) == np.sign(o.coef)).mean()))
    S = pd.DataFrame(out)
    S.to_csv(f"{RES}/retrieval_uncertainty_mc.csv", index=False)
    print(S.round(3).to_string(index=False))
