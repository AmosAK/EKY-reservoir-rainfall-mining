"""Figures 2-7 and S1-S4. Figure 1 (study-area map) was drawn in ArcGIS Pro from
gis/ and data/eky_watershed_mining.csv. Figure 3 needs the daily PRISM export
(data/eky_prism_daily.csv, from earth_engine/eky_prism_drivers.js)."""
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from common import DATA, FIG, LESS, MORE, RES, load, mining

# plain journal style: Arial (Liberation Sans where Arial is absent), boxed axes, inward ticks, no grid
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"],
                     "font.size": 9, "axes.linewidth": 0.8, "axes.grid": False,
                     "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
                     "xtick.major.size": 3.5, "ytick.major.size": 3.5, "xtick.minor.size": 2, "ytick.minor.size": 2,
                     "xtick.major.width": 0.8, "ytick.major.width": 0.8, "legend.frameon": False,
                     "mathtext.default": "regular", "savefig.dpi": 300})
HI, LO, MID = "#B2182B", "#2166AC", "#7F7F7F"   # more-mined, less-mined, in between
S2C, L8C = "black", "black"                      # Sentinel-2 filled circles, Landsat open squares
INK = "black"
M = mining()
ws = M["ws_surface"]
ORDER = ws.sort_values(ascending=False).index.tolist()
fmt = lambda v: "0.03" if 0 < v < 0.05 else f"{v:.1f}"


def save(fig, name):
    fig.savefig(os.path.join(FIG, name), bbox_inches="tight", facecolor="white")
    plt.close(fig)


def panel(ax, letter):
    """MDPI-style panel label, e.g. (A), at the top-left corner outside the axes."""
    ax.text(-0.12, 1.03, f"({letter})", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")


# small horizontal offsets so the three reservoirs at 0-0.03% mining do not hide each other
XOFF = {"Chenoa": -0.35, "Smoky Valley": 0.0, "Cannon Creek": 0.35}
# label offsets (points) for crowded reservoirs: (dx, dy, ha)
LEFT = {"Cave Run", "Grayson", "Dewey"}
BELOW = set()  # set per panel


def pair_plot(ax, x, a, b, c2, cl, below=(), left=None):
    left = LEFT if left is None else left
    """Sentinel-2 (circles) and Landsat (squares) medians, joined per reservoir."""
    x = x.copy()
    if x.loc[["Chenoa", "Smoky Valley", "Cannon Creek"]].max() < 0.5:
        x = x + pd.Series(XOFF).reindex(x.index).fillna(0)
    for lk in b.index:
        if lk in a.index:
            ax.plot([x[lk], x[lk]], [a.loc[lk, c2], b.loc[lk, cl]], color="#9a9a9a", lw=0.6, ls=":", zorder=1)
    ax.scatter(x[a.index], a[c2], s=26, color=S2C, label="Sentinel-2", zorder=3)
    ax.scatter(x[b.index], b[cl], s=24, marker="s", facecolor="white", edgecolor=L8C, lw=0.9, label="Landsat 8/9", zorder=3)
    lab = a[c2].combine(b[cl], max, fill_value=-1e9)
    for lk in lab.index:
        if lk in below:
            lo = a[c2].combine(b[cl], min, fill_value=1e9)[lk]
            ax.annotate(lk, (x[lk], lo), xytext=(0, -6), textcoords="offset points", fontsize=7, color="black",
                        ha="center", va="top")
            continue
        isleft = lk in left
        ax.annotate(lk, (x[lk], lab[lk]), xytext=(-6 if isleft else 6, 4), textcoords="offset points", fontsize=7,
                    color="black", ha="right" if isleft else "left", va="bottom")


# ---------------- Figure 2: workflow ----------------
from matplotlib.patches import FancyArrowPatch, Rectangle


def box(ax, x, y, w, h, title, lines):
    """Plain box (units are inches): bold title and centred lines of text."""
    ax.add_patch(Rectangle((x, y), w, h, fill=False, lw=0.9, ec="black"))
    ax.text(x + w / 2, y + h - 0.1, title, ha="center", va="top", fontsize=9.5, fontweight="bold")
    ax.text(x + w / 2, y + h - 0.32, "\n".join(lines), ha="center", va="top", fontsize=8, linespacing=1.4)


def arrow(ax, x, y0, y1):
    ax.add_patch(FancyArrowPatch((x, y0), (x, y1), arrowstyle="-|>", mutation_scale=9, lw=0.9, color="black",
                                 shrinkA=0, shrinkB=0))


fig = plt.figure(figsize=(10, 5.3))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 10); ax.set_ylim(0, 5.3); ax.axis("off")
top = [("Satellite water quality", ["Sentinel-2, Landsat 8/9", "turbidity, Secchi depth", "37 stations, 2017–2026"]),
       ("Rainfall", ["PRISM daily precipitation", "and temperature", "2016–2026"]),
       ("Watersheds and mining", ["StreamStats watersheds", "KY and VA mine permits", "SkyTruth mine land, 1985–2024"]),
       ("Other watershed data", ["NLCD land cover, forest loss", "roads and slope", "soils (SSURGO), geology (SGMC)"])]
for i, (t, l) in enumerate(top):
    x = 0.1 + i * 2.5
    box(ax, x, 4.25, 2.3, 0.95, t, l)
    arrow(ax, x + 1.15, 4.25, 4.0)
box(ax, 0.1, 3.35, 9.8, 0.65, "Variables for each station-date and watershed",
    ["Turbidity and Secchi depth (in-domain, log10); antecedent rainfall (1–30 days), temperature, days since a 25 mm storm;",
     "% of watershed under permits or mapped as mine land; 5 and 10 km buffers; land cover and other sediment sources"])
arrow(ax, 5, 3.35, 3.1)
box(ax, 0.1, 2.6, 9.8, 0.5, "Mixed-effects models, Sentinel-2 and Landsat 8/9 separately",
    ["Reservoir random effects and station variance component; 11 reservoirs; mining terms tested with t on 9 df"])
mid = [("Between reservoirs", ["Mining level (permits, mine land, buffers)", "Minimum detectable effects"]),
       ("Within reservoirs", ["Rainfall effect, rain × mining", "Storm recovery after 25 mm", "Year-to-year active mining"]),
       ("Trends, 2017–2026", ["Shared and lake-specific trends", "Year × mining", "Seasonal Mann–Kendall"])]
for i, (t, l) in enumerate(mid):
    x = 0.1 + i * 3.35
    arrow(ax, x + 1.55, 2.6, 2.35)
    box(ax, x, 1.4, 3.1, 0.95, t, l)
    arrow(ax, x + 1.55, 1.4, 1.15)
box(ax, 0.1, 0.1, 9.8, 1.05, "Robustness checks",
    ["Permit categories, Kentucky-only permits, Fishtrap excluded, cloud limits, 2017–2025 only;",
     "leave one reservoir out, two-stage test, clustered SEs, thinned record, Landsat replication;",
     "morphology and land-cover covariates; forest loss, years since mining, roads, slope, soils and geology"])
save(fig, "Figure2_workflow.png")

# ---------------- Figure 3: rainfall (needs daily PRISM) ----------------
pf = os.path.join(DATA, "eky_prism_daily.csv")
if os.path.exists(pf):
    p = pd.read_csv(pf, parse_dates=["date"])
    p = p[p.date.dt.year.between(2016, 2025)]
    ann = p.assign(y=p.date.dt.year).groupby(["lake", "station", "y"]).ppt.sum().groupby("lake").mean()
    lat = pd.read_csv(os.path.join(DATA, "paper1", "eky_stations.csv")).groupby("lake").latitude.mean()
    ann = ann.reindex(lat.sort_values().index)
    mon = p.assign(y=p.date.dt.year, m=p.date.dt.month).groupby(["station", "y", "m"]).ppt.sum().reset_index()
    q = mon.groupby("m").ppt.quantile([.25, .5, .75]).unstack()
    fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.6), gridspec_kw=dict(width_ratios=[1, 1.15]))
    a.barh(ann.index, ann.values, color="#BDBDBD", edgecolor="black", lw=0.6, height=0.6)
    for k, v in ann.items():
        a.text(v + 15, k, f"{v:,.0f}", va="center", fontsize=8, color=INK)
    a.set_xlim(0, 1700)
    a.tick_params(axis="y", right=False, left=False)
    a.set_xlabel("Mean annual precipitation, 2016–2025 (mm)")
    panel(a, "A")
    a.grid(axis="y", visible=False)
    b.fill_between(q.index, q[0.25], q[0.75], color="#D9D9D9", lw=0)
    b.plot(q.index, q[0.5], "-o", color="black", ms=3.5, lw=1.1, mfc="white")
    b.set_xticks(range(1, 13), list("JFMAMJJASOND"))
    b.set_ylabel("Monthly precipitation (mm)")
    panel(b, "B")
    save(fig, "Figure3_rainfall.png")
else:
    print("Figure 3 skipped: add data/eky_prism_daily.csv (daily PRISM export) to redraw it.")

# ---------------- Figure 4: Sentinel-2 turbidity time series ----------------
d = load("Sentinel-2", all_lakes=True)
fig, axs = plt.subplots(4, 3, figsize=(10, 9), sharex=True, sharey=True)
for ax, lk in zip(axs.flat, ORDER):
    g = d[d.lake == lk]
    c = HI if lk in MORE else (LO if lk in LESS else MID)
    ax.scatter(g.img_date, g.turb, s=4, color=c, alpha=0.25, lw=0)
    qm = g.set_index("img_date").turb.resample("QS").median()
    ax.plot(qm.index, qm.values, color=c, lw=1.1)
    ax.set_yscale("log")
    ax.set_title(f"{lk} ({fmt(ws[lk])}%{'†' if lk == 'Fishtrap' else ''})", fontsize=9, loc="left")
    ax.text(0.98, 0.95, f"n = {len(g)}", transform=ax.transAxes, ha="right", va="top", fontsize=7.5, color="black")
fig.supylabel("Sentinel-2 turbidity (NTU, log scale)", fontsize=10)
for ax in axs[-1]:
    ax.set_xticks(pd.to_datetime([f"{y}-01-01" for y in range(2017, 2027, 2)]), [str(y) for y in range(2017, 2027, 2)])
fig.tight_layout()
save(fig, "Figure4_turbidity_timeseries.png")

# ---------------- Figure 5: seasonal cycles ----------------
d = load("Sentinel-2")
d["grp"] = np.where(d.lake.isin(MORE), "more", np.where(d.lake.isin(LESS), "less", "mid"))
d["month"] = d.img_date.dt.month
fig, axs = plt.subplots(1, 2, figsize=(8, 3.3))
for ax, (v, lab) in zip(axs, [("turb", "Turbidity (NTU)"), ("secchi", "Secchi depth (m)")]):
    for grp, c, nm in [("more", HI, "More-mined (≥ 13%)"), ("less", LO, "Less-mined (< 8%)")]:
        q = d[d.grp == grp].groupby("month")[v].quantile([.25, .5, .75]).unstack()
        ax.fill_between(q.index, q[0.25], q[0.75], color=c, alpha=0.12, lw=0)
        ax.plot(q.index, q[0.5], "-o" if grp == "more" else "-s", color=c, ms=3.5, lw=1.1, mfc="white", label=nm)
    ax.set_xticks(range(1, 13), list("JFMAMJJASOND"))
    ax.set_ylabel(lab)
axs[0].legend(frameon=False, fontsize=8, loc="upper right")
panel(axs[0], "A"); panel(axs[1], "B")
fig.tight_layout()
save(fig, "Figure5_seasonal_cycles.png")

# ---------------- Figure 6: reservoir medians vs watershed mining ----------------
s2 = pd.read_csv(f"{RES}/reservoir_medians_S2.csv", index_col=0)
l8 = pd.read_csv(f"{RES}/reservoir_medians_L89.csv", index_col=0)
fig, axs = plt.subplots(1, 2, figsize=(10, 3.9))
for ax, (c2, cl, lab) in zip(axs, [("S2_median_turb", "L89_median_turb", "May–Oct median turbidity (NTU)"),
                                  ("S2_median_secchi", "L89_median_secchi", "May–Oct median Secchi depth (m)")]):
    a = s2[s2.S2_n_may_oct >= 20]
    b = l8[l8.L89_n_may_oct >= 20]
    pair_plot(ax, ws, a, b, c2, cl, below=("Paintsville",) if "turb" in c2 else ("Martins Fork",))
    ax.margins(y=0.1)
    ax.set_xlabel("Watershed under surface-mine permits (%)")
    ax.set_ylabel(lab)
axs[0].legend(frameon=False, fontsize=8, loc="upper right")
panel(axs[0], "A"); panel(axs[1], "B")
fig.tight_layout()
save(fig, "Figure6_medians_vs_watershed_mining.png")

# ---------------- Figure 7: turbidity by rain class ----------------
r = pd.read_csv(f"{RES}/turbidity_by_rain_class_S2.csv")
fig, ax = plt.subplots(figsize=(6.2, 3.6))
cls = ["0-5", "5-20", "20-50", ">50"]
for i, (grp, c, off) in enumerate([("More-mined (>= 13%)", HI, -0.12), ("Less-mined (< 8%)", LO, 0.12)]):
    g = r[r.cls == grp].set_index("rain_class").reindex(cls)
    x = np.arange(4) + off
    ax.errorbar(x, g["50%"], yerr=[g["50%"] - g["25%"], g["75%"] - g["50%"]], fmt="o" if i == 0 else "s", color=c, ms=5, mfc="white" if i else c,
                capsize=2.5, lw=0.9, capthick=0.9, label=grp.replace(">=", "≥"))
    for xi, n, low in zip(x, g["count"], g["25%"]):
        ax.text(xi, low - 0.12, f"n = {int(n)}", ha="center", va="top", fontsize=6.5, color="black")
ax.set_xticks(range(4), ["0–5", "> 5–20", "> 20–50", "> 50"])
ax.set_ylim(1.5, None)
ax.set_xlabel("7-day antecedent rainfall (mm)")
ax.set_ylabel("Sentinel-2 turbidity (NTU)")
ax.legend(frameon=False, fontsize=8, loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=2)
save(fig, "Figure7_turbidity_by_rain_class.png")

# ---------------- Figure S1: land within 10 km under permits ----------------
bf = pd.read_csv(os.path.join(DATA, "eky_buffer_mining.csv"))
bf = bf[bf.radius_km == 10].set_index("lake").sort_values("surface_pct")
fig, ax = plt.subplots(figsize=(6.5, 4))
y = np.arange(len(bf))
ax.barh(y - 0.19, bf.surface_pct, height=0.36, color="#4D4D4D", edgecolor="black", lw=0.5, label="Surface permits")
ax.barh(y + 0.19, bf.underground_pct, height=0.36, color="#D9D9D9", edgecolor="black", lw=0.5, label="Underground permits")
ax.set_yticks(y, bf.index)
ax.tick_params(axis="y", right=False, left=False)
ax.set_xlabel("Land within 10 km of stations under mine permits (%)")
ax.grid(axis="y", visible=False)
ax.legend(frameon=False, fontsize=8, loc="lower right")
save(fig, "FigureS1_buffer_mining.png")

# ---------------- Figure S3: medians vs 10 km buffer mining ----------------
bm = M["buf10_surface"]
fig, axs = plt.subplots(1, 2, figsize=(10, 3.9))
for ax, (c2, cl, lab) in zip(axs, [("S2_median_turb", "L89_median_turb", "May–Oct median turbidity (NTU)"),
                                  ("S2_median_secchi", "L89_median_secchi", "May–Oct median Secchi depth (m)")]):
    a = s2[s2.S2_n_may_oct >= 20]
    b = l8[l8.L89_n_may_oct >= 20]
    pair_plot(ax, bm, a, b, c2, cl, left={"Dewey"} if "turb" in c2 else {"Dewey", "Cranks Creek"},
              below=("Grayson", "Martins Fork") if "turb" in c2 else ("Martins Fork",))
    ax.margins(x=0.06, y=0.1)
    ax.set_xlabel("Land within 10 km under surface-mine permits (%)")
    ax.set_ylabel(lab)
axs[0].legend(frameon=False, fontsize=8, loc="upper right")
panel(axs[0], "A"); panel(axs[1], "B")
fig.tight_layout()
save(fig, "FigureS3_medians_vs_buffer_mining.png")

# ---------------- Figure S4: annual anomalies by mining class ----------------
d = load("Sentinel-2")
d["grp"] = np.where(d.lake.isin(MORE), "more", np.where(d.lake.isin(LESS), "less", "mid"))
fig, axs = plt.subplots(1, 2, figsize=(10, 3.6))
for ax, (v, lab) in zip(axs, [("lsec", "Secchi depth anomaly (%)"), ("lturb", "Turbidity anomaly (%)")]):
    d["an"] = d[v] - d.groupby(["station", d.img_date.dt.month])[v].transform("mean")
    for grp, c, nm in [("more", HI, "More-mined (≥ 13%)"), ("less", LO, "Less-mined (< 8%)")]:
        a = d[d.grp == grp].groupby(d.img_date.dt.year).an.median()
        yv = 100 * (10 ** a - 1)
        ax.plot(a.index, yv, "o" if grp == "more" else "s", color=c, ms=4.5, mfc="white" if grp == "less" else c, label=nm)
        k = np.polyfit(a.index, yv, 1)
        ax.plot(a.index, np.polyval(k, a.index), "-" if grp == "more" else "--", color=c, lw=1.0)
    ax.axhline(0, color="black", lw=0.6)
    ax.set_ylabel(lab)
    ax.set_xticks(range(2017, 2027, 1), [str(x)[2:] if x < 2026 else "26*" for x in range(2017, 2027)])
    ax.set_xlabel("Year (*Jan–Sep)")
axs[0].legend(frameon=False, fontsize=8)
panel(axs[0], "A"); panel(axs[1], "B")
fig.tight_layout()
save(fig, "FigureS4_annual_anomalies.png")
print("figures written to", FIG)

# ---------------- Figure S2: SkyTruth active mine land by year ----------------
sk = pd.read_csv(os.path.join(DATA, "eky_skytruth_mining_by_year.csv"))
fig, axs = plt.subplots(4, 3, figsize=(10, 8), sharex=True, sharey=True)
for ax, lk in zip(axs.flat, ORDER):
    g = sk[sk.lake == lk]
    c = HI if lk in MORE else (LO if lk in LESS else MID)
    ax.axvspan(2017, 2024.5, color="#EDEDED", lw=0, zorder=0)
    ax.fill_between(g.year, g.mined_pct, color=c, alpha=0.2, lw=0)
    ax.plot(g.year, g.mined_pct, color=c, lw=1.0)
    ax.set_title(f"{lk} ({fmt(ws[lk])}% permits)", fontsize=9, loc="left")
for ax in axs[:, 0]:
    ax.set_ylabel("Active mine land (%)")
for ax in axs[-1]:
    ax.set_xticks(range(1985, 2026, 10))
fig.tight_layout()
save(fig, "FigureS2_skytruth_active_mining.png")
