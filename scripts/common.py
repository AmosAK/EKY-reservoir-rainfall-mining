"""Shared data loading and model helpers for the EKY rainfall-mining analysis.

Inputs
- data/paper1/eky_timeseries_*.csv : station-level satellite water-quality series
  archived dataset, Zenodo 10.5281/zenodo.24413005
  (fetched by scripts/00_get_inputs.py).
- data/eky_prism_antecedent_by_image.csv : PRISM antecedent rainfall/temperature
  for every station-date (earth_engine/eky_prism_drivers.js + provenance/prism.py).
- data/eky_watershed_mining.csv, data/eky_buffer_mining.csv : mining extent.
"""
import os
import warnings

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy.stats import t as tdist

warnings.filterwarnings("ignore")

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
RES = os.path.join(ROOT, "results")
FIG = os.path.join(ROOT, "figures")
os.makedirs(RES, exist_ok=True)
os.makedirs(FIG, exist_ok=True)

START, END = "2017-03-28", "2026-10-01"
DF = 9  # 11 reservoirs - 2
T975 = tdist.ppf(0.975, DF)
ZT = tdist.ppf(0.975, DF) + tdist.ppf(0.80, DF)
RESP = {"lturb": "Turbidity", "lsec": "Secchi depth"}
BASE = "rain7 + rain1 + sin_m + cos_m + tmean_c + year_c"
MORE = ["Buckhorn", "Dewey", "Martins Fork", "Cranks Creek"]          # >= 13 %
LESS = ["Grayson", "Paintsville", "Cannon Creek", "Chenoa", "Smoky Valley"]  # < 8 %

SENSORS = {
    "Sentinel-2": "eky_timeseries_sentinel2.csv",
    "Landsat 8/9": "eky_timeseries_landsat89.csv",
}


def mining():
    ws = pd.read_csv(os.path.join(DATA, "eky_watershed_mining.csv")).set_index("lake")
    ky = pd.read_csv(os.path.join(DATA, "eky_watershed_mining_KYonly.csv")).set_index("lake")
    bf = pd.read_csv(os.path.join(DATA, "eky_buffer_mining.csv"))
    bf = bf[bf.radius_km == 10].set_index("lake")
    sk = pd.read_csv(os.path.join(DATA, "eky_skytruth_mining.csv")).set_index("lake")
    return {
        "sky_ever": sk.sky_ever_pct,          # SkyTruth: ever mapped as mine land, 1985-2024
        "sky_recent": sk.sky_recent_pct,      # SkyTruth: mapped as mine land in 2015-2024
        "ws_surface": ws.surface_pct,
        "ws_all": ws.all_permits_pct,
        "ws_active": ws.active_pct,
        "ws_recent": ws.issued_2010plus_pct,
        "ws_surface_KYonly": ky.surface_pct,
        "buf10_surface": bf.surface_pct,
    }


def load(sensor, all_lakes=False, require_all=True):
    """Return the modelling table for one sensor.

    In-domain filter: a station-date is kept when turbidity and Secchi depth
    are both in-domain (require_all=True), as in all driver models.
    """
    d = pd.read_csv(os.path.join(DATA, "paper1", SENSORS[sensor]), parse_dates=["img_date"])
    c = pd.read_csv(os.path.join(DATA, "eky_prism_antecedent_by_image.csv"), parse_dates=["img_date"])
    c = c[c.sensor_group == sensor].drop(columns="sensor_group")
    d = d.merge(c, on=["station", "img_date"], how="left", validate="one_to_one")
    d = d[(d.img_date >= START) & (d.img_date < END)]
    if require_all:
        d = d[d.turb_in_domain & d.secchi_in_domain].copy()
    if not all_lakes:
        d = d[d.lake != "Cave Run"]
    for v, n in [("turb", "lturb"), ("secchi", "lsec")]:
        d[n] = np.log10(d[v])
    d["rain7"] = np.log1p(d.ppt_7d)
    d["rain1"] = np.log1p(d.ppt_1d)
    d["rain14"] = np.log1p(d.ppt_14d)
    d["rain30"] = np.log1p(d.ppt_30d)
    doy = d.img_date.dt.dayofyear
    d["sin_m"] = np.sin(2 * np.pi * doy / 365.25)
    d["cos_m"] = np.cos(2 * np.pi * doy / 365.25)
    d["year_c"] = (d.img_date.dt.year + doy / 365.25) - 2021.5
    d["tmean_c"] = d.tmean_7d - d.tmean_7d.mean()
    d = d.dropna(subset=["rain7", "rain1", "tmean_c"]).reset_index(drop=True)
    m = mining()
    d["mine10"] = d.lake.map(m["ws_surface"]) / 10
    return d


def fit(formula, d, re="1"):
    """Linear mixed model: reservoir random effects + station variance component.

    Tries three optimizers and keeps the converged fit with the highest REML
    log-likelihood ("best of three optimizers").
    """
    fits = []
    for meth in ["lbfgs", "powell", "nm"]:
        try:
            m = smf.mixedlm(formula, d, groups=d["lake"], re_formula=re,
                            vc_formula={"station": "0+C(station)"}).fit(reml=True, method=meth, maxiter=5000)
        except Exception:
            continue
        if np.isfinite(m.llf):
            fits.append(m)
    ok = [m for m in fits if m.converged] or fits
    # first optimizer wins ties, so results do not flip between equivalent optima
    best = ok[0]
    for m in ok[1:]:
        if m.llf > best.llf + 1e-3:
            best = m
    return best


def pct(v, k=1.0):
    return 100 * (10 ** (v * k) - 1)


def t_p(est, se, df=DF):
    return 2 * (1 - tdist.cdf(abs(est / se), df))


def mining_term(m, term, k=1.0, df=DF):
    est, se = m.params[term], m.bse[term]
    q = tdist.ppf(0.975, df)
    return dict(estimate_pct=pct(est, k), ci_lo=pct(est - q * se, k), ci_hi=pct(est + q * se, k),
                p_t=t_p(est, se, df), p_normal=m.pvalues[term], se_log=se,
                MDE_pct=pct((tdist.ppf(0.975, df) + tdist.ppf(0.80, df)) * se, k))


def watershed_rain():
    """Watershed-mean PRISM antecedent rainfall per reservoir and date (Section 2.4).

    Input: data/eky_prism_watershed_daily.csv (earth_engine/eky_prism_watershed.js). The windows exclude the image
    day, as for station rainfall.
    """
    w = pd.read_csv(os.path.join(DATA, "eky_prism_watershed_daily.csv"), parse_dates=["date"])
    out = []
    for lake, g in w.sort_values("date").groupby("lake"):
        g = g.set_index("date").asfreq("D")
        r = g.ppt
        out.append(pd.DataFrame({
            "lake": lake,
            "wppt_1d": r.shift(1),
            "wppt_7d": r.rolling(7, min_periods=7).sum().shift(1),
            "wppt_30d": r.rolling(30, min_periods=30).sum().shift(1),
            "wtmean_7d": g.tmean.rolling(7, min_periods=7).mean(),
        }, index=g.index).reset_index().rename(columns={"date": "img_date"}))
    return pd.concat(out, ignore_index=True)


def load_ws(sensor):
    """load() plus watershed-mean rainfall (wrain7, wrain1)."""
    d = load(sensor).merge(watershed_rain(), on=["lake", "img_date"], how="left", validate="many_to_one")
    d["wrain7"] = np.log1p(d.wppt_7d)
    d["wrain1"] = np.log1p(d.wppt_1d)
    return d
