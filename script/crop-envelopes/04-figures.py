"""Step 4. Figures for every crop and one overview, written to docs/figures/ for the website.

Maps are drawn in the Equal Earth projection (EPSG:8857). Coordinates stay in WGS84 everywhere else.
Colours are colour-blind safe: ColorBrewer Dark2 for the three groups, YlGnBu for the sequential scale.
Groups also differ by marker shape, so the figures read without colour.

    python script/crop-envelopes/04-figures.py            all crops and the overview
    python script/crop-envelopes/04-figures.py cowpea     one crop
"""

# Shows: per crop, (1) a world map of landrace, wild relative and production cells, (2) yearly rainfall against mean
#   daily maximum and minimum temperature for the three groups with production gaps marked, (3) a map of production
#   cells coloured by climate distance to the nearest landrace site, (4) the shortlist in rainfall and temperature.
#   The overview shows the gap share of each crop with its bootstrap interval, for yearly and rainy-season climate.
# Methods:
# 1. Records were gridded to 0.05 degree cells. Landrace coordinates shared by 10 or more accessions were dropped.
# 2. Each cell takes its 2014 to 2023 mean rainfall (CHIRPS v3) and temperature (CHIRTS-ERA5).
# 3. Rainfall (log10), day and night temperature were standardised with the landrace cells of the crop.
# 4. A production cell is a gap when its nearest landrace cell is farther than the 95th percentile of the
#    nearest-neighbour distances among landrace cells.
# 5. The rainy season is the wettest window of four consecutive months in the monthly means.
# 6. Intervals in the overview are 95% bootstrap intervals over production cells.

import json
import sys
from pathlib import Path

import geopandas as gpd
import matplotlib

if __name__ == "__main__":
    matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import COL, CROPS, DATA, DOCS, OUT

EQ = "EPSG:8857"
plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "axes.titleweight": "regular",
    "legend.frameon": False, "savefig.dpi": 200, "savefig.bbox": "tight", "xtick.direction": "out", "ytick.direction": "out",
})
world = gpd.read_file(DATA / "world-map" / "world_borders_adm0.shp").to_crs(4326)
world_eq = world[world.NAME != "Antarctica"].to_crs(EQ)


def project(df):
    return gpd.GeoDataFrame(df, geometry=gpd.points_from_xy(df.lon, df.lat), crs=4326).to_crs(EQ)


def frame(ax, lon0, lon1, lat0, lat1):
    xs = np.r_[np.linspace(lon0, lon1, 20), np.linspace(lon0, lon1, 20)]
    ys = np.r_[np.full(20, lat0), np.full(20, lat1)]
    box = gpd.GeoSeries(gpd.points_from_xy(xs, ys), crs=4326).to_crs(EQ)
    ax.set_xlim(box.x.min(), box.x.max())
    ax.set_ylim(box.y.min(), box.y.max())
    ax.set_axis_off()


def base(ax):
    world_eq.plot(ax=ax, color="#f2f2f2", edgecolor="#b5b5b5", linewidth=0.3, zorder=0)


def rain_axis(ax, lo):
    ax.set_xscale("log")
    ax.set_xlim(lo, 6000)
    ticks = [t for t in (3, 10, 30, 100, 300, 1000, 3000) if t >= lo and (t != 3 or lo <= 3)]
    ax.set_xticks(ticks)
    ax.set_xticklabels([str(t) if t < 1000 else f"{t // 1000}k" for t in ticks])
    ax.set_xlabel("Rainfall (mm per year, log scale)")


def crop_figures(slug):
    c = CROPS.loc[slug]
    out = DOCS / "figures" / slug
    out.mkdir(parents=True, exist_ok=True)
    u = pd.read_csv(OUT / slug / "cells.csv", dtype={"id": str})
    res = json.loads((OUT / slug / "results.json").read_text())
    sl = pd.read_csv(OUT / slug / "shortlist-50.csv", dtype={"cell_id": str})
    thr = res["threshold"]
    lr, wild, prod = u[u.n_landrace > 0], u[u.n_wild > 0], u[u.n_production > 0]
    gaps = prod[prod.gap == True]  # noqa: E712
    low = c["name"] if c["name"].startswith("African") else c["name"].lower()
    groups = [("landrace", lr, "o", 4, "Landrace accessions"), ("wild", wild, "^", 6, "Wild relatives"), ("production", prod, "s", 4, "Production pixels")]
    groups = [g for g in groups if len(g[1])]
    handles = [Line2D([], [], marker=m, linestyle="", color=COL[k], markersize=5, label=f"{lab} ({len(d):,} cells)") for k, d, m, s, lab in groups]

    # figure 1. where the cells are
    fig, ax = plt.subplots(figsize=(7.2, 3.8))
    base(ax)
    for key, d, m, s, label in groups:
        g = project(d)
        ax.scatter(g.geometry.x, g.geometry.y, s=s, marker=m, color=COL[key], alpha=0.5 if key == "landrace" else 0.65, linewidths=0, zorder=2, rasterized=True)
    frame(ax, -130, 155, -47, 68)
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=3, handletextpad=0.2, columnspacing=1.5)
    ax.set_title(f"Where {low} was collected and where it is grown" if len(prod) else f"Where {low} and its wild relatives were collected")
    fig.savefig(out / "fig1-map.png")
    plt.close(fig)

    # figure 2. the envelope
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3), sharex=True)
    lo = 2.5 if u.rain_mm_year.min() < 8 else 8 if u.rain_mm_year.min() < 25 else 25
    many = len(gaps) > 150
    for ax, var, lab in [(axes[0], "tmax_c", "Mean daily maximum temperature (°C)"), (axes[1], "tmin_c", "Mean daily minimum temperature (°C)")]:
        for key, d, m, s, label in groups:
            ax.scatter(d.rain_mm_year.clip(lower=lo * 1.05), d[var], s=s + 1, marker=m, color=COL[key], alpha=0.3 if key == "landrace" else 0.5,
                       linewidths=0, zorder={"landrace": 1, "wild": 2, "production": 3}[key], rasterized=True)
        if len(gaps):
            ax.scatter(gaps.rain_mm_year.clip(lower=lo * 1.05), gaps[var], s=5 if many else 14, marker="D", facecolor="none", edgecolor="black",
                       linewidths=0.35 if many else 0.6, alpha=0.8 if many else 1, zorder=4)
        rain_axis(ax, lo)
        ax.set_ylabel(lab)
        ax.margins(y=0.04)
    h2 = [Line2D([], [], marker=m, linestyle="", color=COL[k], markersize=5, label=lab) for k, d, m, s, lab in groups]
    if len(gaps):
        h2.append(Line2D([], [], marker="D", linestyle="", markerfacecolor="none", color="black", markersize=4.5, label="Production gap"))
    fig.legend(handles=h2, loc="lower center", ncol=4, handletextpad=0.2, columnspacing=1.5, bbox_to_anchor=(0.5, -0.06))
    fig.suptitle(f"Climate envelope of {low}, 2014 to 2023", x=0.07, y=0.99, ha="left", fontsize=9)
    fig.tight_layout(w_pad=2)
    fig.savefig(out / "fig2-envelope.png")
    plt.close(fig)

    # figure 3. production cells by distance to the collection
    if len(prod):
        fig, ax = plt.subplots(figsize=(7.2, 3.8))
        base(ax)
        g_lr = project(lr)
        ax.scatter(g_lr.geometry.x, g_lr.geometry.y, s=2, marker="o", color="#9a9a9a", linewidths=0, zorder=1, rasterized=True)
        gp = project(prod.sort_values("d_collection"))
        vmax = round(thr * 1.6, 2)
        sc = ax.scatter(gp.geometry.x, gp.geometry.y, c=gp.d_collection.clip(upper=vmax), cmap="YlGnBu", vmin=0, vmax=vmax, s=7, marker="s",
                        edgecolor="#555555", linewidths=0.1, zorder=2, rasterized=True)
        gg = gp[gp.gap == True]  # noqa: E712
        ax.scatter(gg.geometry.x, gg.geometry.y, s=7 if len(gg) > 150 else 18, marker="D", facecolor="none", edgecolor="black",
                   linewidths=0.4 if len(gg) > 150 else 0.6, zorder=3)
        lon0, lon1, lat0, lat1 = prod.lon.min() - 6, prod.lon.max() + 6, prod.lat.min() - 5, prod.lat.max() + 5
        if lon1 - lon0 > 200:
            lon0, lon1, lat0, lat1 = -130, 155, max(lat0, -50), min(lat1, 70)
        frame(ax, max(lon0, -179), min(lon1, 179), max(lat0, -55), min(lat1, 72))
        cb = fig.colorbar(sc, ax=ax, shrink=0.7, pad=0.02, ticks=[0, thr, vmax])
        cb.ax.set_yticklabels(["0", f"{thr:.2f} gap", f"{vmax:.2f}+"])
        cb.set_label("Climate distance to the nearest\nlandrace site (standard deviations)", fontsize=8)
        ax.legend(handles=[Line2D([], [], marker="s", linestyle="", markerfacecolor="#7fcdbb", markeredgecolor="#555555", markersize=5, label="Production pixel"),
                           Line2D([], [], marker="D", linestyle="", markerfacecolor="none", color="black", markersize=4.5, label=f"Gap ({len(gg):,})"),
                           Line2D([], [], marker="o", linestyle="", color="#9a9a9a", markersize=3, label="Landrace collection site")],
                  loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=3, handletextpad=0.2, columnspacing=1.5)
        g = res["gaps"]
        ax.set_title(f"{g['gap_cells']:,} of {g['production_cells']:,} {low} production cells ({g['gap_share_pct']}%) have no close climate match among landrace sites")
        fig.savefig(out / "fig3-gaps.png")
        plt.close(fig)

    # figure 4. the shortlist
    fig, ax = plt.subplots(figsize=(7.2, 3.5))
    lo = 100 if lr.rain_mm_year.min() > 100 else 25 if lr.rain_mm_year.min() > 25 else 8 if lr.rain_mm_year.min() > 8 else 2.5
    ax.scatter(lr.rain_mm_year.clip(lower=lo * 1.05), lr.tmean_c, s=4, color="#c9c9c9", linewidths=0, zorder=1, rasterized=True)
    if len(prod):
        ax.scatter(prod.rain_mm_year.clip(lower=lo * 1.05), prod.tmean_c, s=4, marker="s", color=COL["production"], alpha=0.3, linewidths=0, zorder=2, rasterized=True)
    role = {"faces a gap": ("D", "#000000"), "edge of the envelope": ("^", COL["wild"]), "inside the envelope": ("o", COL["landrace"]),
            "centre of the envelope": ("*", COL["landrace"])}
    sl["role_short"] = sl.role.str.replace(r" \(.*", "", regex=True)
    hs = []
    for r, (m, col) in role.items():
        d = sl[sl.role_short == r]
        if len(d):
            ax.scatter(d.rain_mm_year, d.tmean_c, s=70 if m == "*" else 30, marker=m, facecolor=col, edgecolor="white", linewidths=0.6, zorder=4)
            hs.append(Line2D([], [], marker=m, linestyle="", color=col, markersize=8 if m == "*" else 5.5, label=f"{r.capitalize()} ({len(d)})"))
    hs.append(Line2D([], [], marker="o", linestyle="", color="#c9c9c9", markersize=3.5, label="Other landrace sites"))
    if len(prod):
        hs.append(Line2D([], [], marker="s", linestyle="", color=COL["production"], alpha=0.5, markersize=3.5, label="Production pixels"))
    rain_axis(ax, lo)
    ax.set_ylabel("Mean temperature (°C)")
    ax.margins(y=0.05)
    ax.legend(handles=hs, loc="center left", bbox_to_anchor=(1.01, 0.5), handletextpad=0.2, title="Shortlisted accessions", alignment="left")
    ax.set_title(f"{len(sl)} {low} accessions that span the envelope" + (" and face the gaps" if (sl.role_short == "faces a gap").any() else ""))
    fig.savefig(out / "fig4-shortlist.png")
    plt.close(fig)


def overview():
    s = pd.read_csv(OUT / "summary.csv").dropna(subset=["gap_share_pct"]).sort_values("gap_share_pct")
    fig, ax = plt.subplots(figsize=(7.2, 3.3))
    y = np.arange(len(s))
    ax.hlines(y, s.gap_share_ci_low, s.gap_share_ci_high, color=COL["production"], linewidth=1.6, zorder=2)
    ax.scatter(s.gap_share_pct, y, s=34, color=COL["production"], zorder=3, label="Yearly climate, with 95% interval")
    ax.scatter(s.gap_share_season_pct, y, s=30, marker="D", facecolor="white", edgecolor=COL["wild"], linewidths=1.2, zorder=3, label="Rainy-season climate")
    for yi, r in zip(y, s.itertuples()):
        ax.text(max(r.gap_share_ci_high, r.gap_share_season_pct) + 1.3, yi, f"{r.gap_share_pct:.1f}%", va="center", fontsize=8)
    ax.set_yticks(y)
    ax.set_yticklabels(s.crop, fontsize=9)
    ax.set_xlim(0, max(s.gap_share_ci_high.max(), s.gap_share_season_pct.max()) * 1.15 + 1)
    ax.set_ylim(-0.6, len(s) - 0.4)
    ax.set_xlabel("Production cells without a close climate match among landrace sites (%)")
    ax.legend(loc="lower right", handletextpad=0.3)
    ax.set_title("Share of production cells that are climate gaps, by crop")
    (DOCS / "figures").mkdir(parents=True, exist_ok=True)
    fig.savefig(DOCS / "figures" / "overview-gaps.png")
    plt.close(fig)


if __name__ == "__main__":
    for slug in sys.argv[1:] or list(CROPS.index):
        crop_figures(slug)
        print("figures", slug, flush=True)
    overview()
