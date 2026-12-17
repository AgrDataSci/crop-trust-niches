"""Step 4. Figures, written to output/cowpea-envelope/ and copied to docs/figures/ for the website.

Maps are drawn in the Equal Earth projection (EPSG:8857). Coordinates stay in WGS84 everywhere else.
Colours are colour-blind safe: ColorBrewer Dark2 for the three groups, YlGnBu for the sequential scale.
Groups also differ by marker shape, so the figures read without colour.

Run from the repository root:  python script/cowpea-envelope/04-figures.py
"""

import json
import shutil
import sys
from pathlib import Path

import geopandas as gpd
import matplotlib

if __name__ == "__main__":
    matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import COL, DATA, DOCS, OUT

EQ = "EPSG:8857"
plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.spines.top": False, "axes.spines.right": False, "axes.titlelocation": "left", "axes.titleweight": "regular",
    "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight", "xtick.direction": "out", "ytick.direction": "out",
})
FIGURES = {}     # name -> figure, kept open so a caller can inspect them

cells = pd.read_csv(OUT / "cells.csv", dtype={"id": str})
gaps = pd.read_csv(OUT / "production-gaps.csv", dtype={"id": str})
sl = pd.read_csv(OUT / "shortlist-50.csv", dtype={"cell_id": str})
res = json.loads((OUT / "results.json").read_text())
thr = res["gaps"]["threshold"]
u = cells[cells.usable]
lr, wild, prod = u[u.n_landrace > 0], u[u.n_wild > 0], u[u.n_production > 0]
world = gpd.read_file(DATA / "world-map" / "world_borders_adm0.shp").to_crs(4326)
world = world[world.NAME != "Antarctica"]


def project(df):
    return gpd.GeoDataFrame(df, geometry=gpd.points_from_xy(df.lon, df.lat), crs=4326).to_crs(EQ)


def frame(ax, lon0, lon1, lat0, lat1):
    box = gpd.GeoSeries(gpd.points_from_xy([lon0, lon1, lon0, lon1], [lat0, lat0, lat1, lat1]), crs=4326).to_crs(EQ)
    ax.set_xlim(box.x.min(), box.x.max())
    ax.set_ylim(box.y.min(), box.y.max())
    ax.set_axis_off()


def base(ax):
    world.to_crs(EQ).plot(ax=ax, color="#f2f2f2", edgecolor="#b5b5b5", linewidth=0.3, zorder=0)


def save(fig, name):
    fig.savefig(OUT / f"{name}.png")
    FIGURES[name] = fig


GROUPS = [("landrace", lr, "o", 5, "Landrace accessions"), ("wild", wild, "^", 7, "Wild cowpea"),
          ("production", prod, "s", 5, "Production pixels")]

# --- figure 1. where the cells are ----------------------------------------------------------------
fig, ax = plt.subplots(figsize=(7.2, 3.9))
base(ax)
for key, d, m, s, label in GROUPS:
    g = project(d)
    ax.scatter(g.geometry.x, g.geometry.y, s=s, marker=m, color=COL[key], alpha=0.55 if key == "landrace" else 0.7, linewidths=0, zorder=2)
frame(ax, -125, 130, -36, 50)
ax.legend(handles=[Line2D([], [], marker=m, linestyle="", color=COL[k], markersize=5, label=f"{lab} ({len(d):,} cells)")
                   for k, d, m, s, lab in GROUPS], loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=3, handletextpad=0.2, columnspacing=1.5)
ax.set_title("Cowpea collection sites reach far beyond the West African production core")
save(fig, "fig1-map")

# --- figure 2. the envelope -----------------------------------------------------------------------
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.3), sharex=True)
for ax, var, lab in [(axes[0], "tmax_c", "Mean daily maximum temperature (°C)"), (axes[1], "tmin_c", "Mean daily minimum temperature (°C)")]:
    for key, d, m, s, label in GROUPS:
        ax.scatter(d.rain_mm_year, d[var], s=s + 1, marker=m, color=COL[key], alpha=0.35 if key == "landrace" else 0.55,
                   linewidths=0, zorder={"landrace": 1, "wild": 2, "production": 3}[key], rasterized=True)
    g = gaps[gaps.gap]
    ax.scatter(g.rain_mm_year, g[var], s=26, marker="D", facecolor="none", edgecolor="black", linewidths=0.8, zorder=4)
    ax.set_xscale("log")
    ax.set_xlim(8, 5000)
    ax.set_xticks([10, 30, 100, 300, 1000, 3000])
    ax.set_xticklabels(["10", "30", "100", "300", "1k", "3k"])
    ax.set_xlabel("Rainfall (mm per year, log scale)")
    ax.set_ylabel(lab)
    ax.margins(y=0.04)
axes[0].legend(handles=[Line2D([], [], marker=m, linestyle="", color=COL[k], markersize=5, label=lab) for k, d, m, s, lab in GROUPS]
               + [Line2D([], [], marker="D", linestyle="", markerfacecolor="none", color="black", markersize=5, label="Production gap")],
               loc="lower left", handletextpad=0.2, borderaxespad=0.2)
fig.suptitle("Production climates sit inside the collection's envelope, at its hot edge", x=0.07, y=0.99, ha="left", fontsize=9)
fig.tight_layout(w_pad=2)
save(fig, "fig2-envelope")

# --- figure 3. gaps in West Africa ----------------------------------------------------------------
fig, ax = plt.subplots(figsize=(7.2, 3.7))
base(ax)
g_lr = project(lr)
ax.scatter(g_lr.geometry.x, g_lr.geometry.y, s=4, marker="o", color="#8a8a8a", linewidths=0, zorder=1)
gp = project(gaps)
sc = ax.scatter(gp.geometry.x, gp.geometry.y, c=gp.d_collection, cmap="YlGnBu", vmin=0, vmax=0.3, s=11, marker="s",
                edgecolor="#555555", linewidths=0.15, zorder=2)
gg = gp[gp.gap]
ax.scatter(gg.geometry.x, gg.geometry.y, s=34, marker="D", facecolor="none", edgecolor="black", linewidths=0.9, zorder=3)
frame(ax, -18, 17, 3.5, 18.5)
for name, lon, lat in [("Niger", 9.5, 17.2), ("Nigeria", 4.6, 10.2), ("Burkina Faso", -1.6, 15.3), ("Mali", -5.5, 16.8),
                       ("Cameroon", 14.6, 4.3), ("Senegal", -15.0, 17.3), ("Chad", 15.9, 15.5)]:
    p = gpd.GeoSeries(gpd.points_from_xy([lon], [lat]), crs=4326).to_crs(EQ)
    ax.text(p.x[0], p.y[0], name, fontsize=8, color="#333333", ha="center", va="center", zorder=5,
            path_effects=[pe.withStroke(linewidth=2.2, foreground="white")])
cb = fig.colorbar(sc, ax=ax, shrink=0.72, pad=0.02, ticks=[0, 0.1, thr, 0.3])
cb.ax.set_yticklabels(["0", "0.1", f"{thr:.2f} gap", "0.3+"])
cb.set_label("Climate distance to the nearest\ncollection site (standard deviations)", fontsize=8)
ax.legend(handles=[Line2D([], [], marker="s", linestyle="", markerfacecolor="#7fcdbb", markeredgecolor="#555555", markersize=5, label="Production pixel"),
                   Line2D([], [], marker="D", linestyle="", markerfacecolor="none", color="black", markersize=5, label="Gap"),
                   Line2D([], [], marker="o", linestyle="", color="#8a8a8a", markersize=3, label="Landrace collection site")],
          loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=3, handletextpad=0.2, columnspacing=1.5)
ax.set_title(f"All {int(gaps.gap.sum())} gaps lie on the dry edge of the Sahel in eastern Niger")
save(fig, "fig3-gaps-west-africa")

# --- figure 4. distance distributions -------------------------------------------------------------
fig, ax = plt.subplots(figsize=(3.25, 2.5))
series = [("All production systems", np.sort(gaps.d_collection.values), COL["production"], "-"),
          ("High-input layer only\n(the 2024 sample)", np.sort(u.d_collection_hi.dropna().values), COL["neutral"], "--")]
for label, v, c, ls in series:
    ax.step(v, np.arange(1, len(v) + 1) / len(v) * 100, where="post", color=c, linestyle=ls, linewidth=1.4, label=label)
ax.axvline(thr, color="black", linewidth=0.8, linestyle=":")
ax.text(thr + 0.008, 88, "gap threshold", fontsize=8, va="center")
ax.legend(loc="lower left", bbox_to_anchor=(0.46, 0.08), handlelength=1.6, borderaxespad=0)
ax.set_xlim(0, 0.42)
ax.set_ylim(0, 101)
ax.set_xticks([0, 0.1, 0.2, 0.3, 0.4])
ax.set_xlabel("Climate distance to the nearest\ncollection site (standard deviations)")
ax.set_ylabel("Production pixels within\nthat distance (%)")
ax.set_title("Most production pixels have\na close climate match")
save(fig, "fig4-distance")

# --- figure 5. the shortlist ----------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(7.2, 3.6))
ax.scatter(lr.rain_mm_year, lr.tmean_c, s=5, color="#c9c9c9", linewidths=0, zorder=1, rasterized=True)
ax.scatter(prod.rain_mm_year, prod.tmean_c, s=5, marker="s", color=COL["production"], alpha=0.35, linewidths=0, zorder=2, rasterized=True)
ROLE = {"faces a gap": ("D", "#000000"), "edge of the envelope": ("^", COL["wild"]), "inside the envelope": ("o", COL["landrace"]),
        "centre of the envelope": ("*", COL["landrace"])}
sl["role_short"] = sl.role.str.replace(r" \(.*", "", regex=True)
for r, (m, c) in ROLE.items():
    d = sl[sl.role_short == r]
    ax.scatter(d.rain_mm_year, d.tmean_c, s=70 if m == "*" else 34, marker=m, facecolor=c, edgecolor="white", linewidths=0.6, zorder=4)
ax.set_xscale("log")
ax.set_xlim(25, 5000)
ax.set_xticks([30, 100, 300, 1000, 3000])
ax.set_xticklabels(["30", "100", "300", "1k", "3k"])
ax.set_xlabel("Rainfall (mm per year, log scale)")
ax.set_ylabel("Mean temperature (°C)")
ax.margins(y=0.05)
ax.legend(handles=[Line2D([], [], marker=m, linestyle="", color=c, markersize=8 if m == "*" else 5.5,
                          label=f"{r.capitalize()} ({int((sl.role_short == r).sum())})") for r, (m, c) in ROLE.items()]
          + [Line2D([], [], marker="o", linestyle="", color="#c9c9c9", markersize=3.5, label="Other landrace sites"),
             Line2D([], [], marker="s", linestyle="", color=COL["production"], alpha=0.5, markersize=3.5, label="Production pixels")],
          loc="lower left", handletextpad=0.2, title="Shortlisted accessions", alignment="left")
ax.set_title("Fifty accessions that span the envelope and face the gaps")
save(fig, "fig5-shortlist")

if __name__ == "__main__":
    (DOCS / "figures").mkdir(parents=True, exist_ok=True)
    for name, fig in FIGURES.items():
        shutil.copy(OUT / f"{name}.png", DOCS / "figures" / f"{name}.png")
        plt.close(fig)
    print("wrote", ", ".join(FIGURES))
