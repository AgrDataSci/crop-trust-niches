"""Step 3. Climate envelope of the collection, gaps against production areas, and a shortlist.

Reads data/environment/cowpea/climate-2014-2023.csv and accessions.csv and writes to
output/cowpea-envelope/

    cells.csv               every cell with climate, standardised values, country, flags and distances
    envelope-summary.csv    quantiles of rainfall and temperature by group
    joint-extremes.csv      accessions and cells in the hot-dry, hot-wet, cold-dry and cold-wet corners
    production-gaps.csv     each production cell, its nearest collection cell in climate space, gap or not
    gap-summary.csv         share of production cells that are gaps, by region and by what drives the gap
    wild-contribution.csv   what the wild cowpea sites add to the landrace envelope
    shortlist-50.csv        fifty accessions chosen to cover the envelope and face the gaps
    isolated-accessions-to-check.csv  lone accessions far from every other one in climate, for a coordinate check
    results.json            the numbers quoted in the README and on the website

Run from the repository root:  python script/cowpea-envelope/03-envelope-gaps-shortlist.py
"""

import json
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DATA, ENV, GAP_QUANTILE, N_SHORTLIST, OUT, SEED

OUT.mkdir(parents=True, exist_ok=True)
ARID_MM = 250          # mm per year. Below this a site is unlikely to grow rainfed cowpea
SOURCE_ORDER = ["iita", "genesys", "usda", "wiews", "gbif"]   # preference when a cell holds several accessions
N_GAP_FACING = 10      # shortlist places reserved for accessions nearest to the production gaps
R = {}                 # results for results.json

cells = pd.read_csv(ENV / "climate-2014-2023.csv", dtype={"id": str})
acc = pd.read_csv(ENV / "accessions.csv", dtype={"cell_id": str})

# --- country and region of each cell -----------------------------------------------------------
world = gpd.read_file(DATA / "world-map" / "world_borders_adm0.shp").to_crs(4326)[["NAME", "CONTINENT", "SUBREGION", "geometry"]]
pts = gpd.GeoDataFrame(cells[["id"]], geometry=gpd.points_from_xy(cells.lon, cells.lat), crs=4326)
joined = gpd.sjoin(pts, world, how="left", predicate="within")
joined = joined[~joined.index.duplicated()]
# cells just off the coastline of the border file take the nearest country within about 50 km
miss = joined.NAME.isna()
if miss.any():
    eq = "EPSG:8857"   # Equal Earth, metres
    near = gpd.sjoin_nearest(pts[miss.values].to_crs(eq), world.to_crs(eq), how="left", max_distance=50_000)
    near = near[~near.index.duplicated()]
    for c in ["NAME", "CONTINENT", "SUBREGION"]:
        joined.loc[miss, c] = near[c].reindex(joined.index[miss]).values
cells["country"] = joined.NAME.values
cells["continent"] = joined.CONTINENT.values
REGION = {"Western Africa": "West Africa", "Eastern Africa": "East Africa", "Middle Africa": "Central Africa",
          "Southern Africa": "Southern Africa", "Northern Africa": "North Africa"}
cells["region"] = [REGION.get(sub, {"North America": "Americas", "South America": "Americas", "Asia": "Asia", "Europe": "Europe",
                                    "Oceania": "Oceania"}.get(con, "Unassigned")) for sub, con in zip(joined.SUBREGION, joined.CONTINENT)]
cells["africa"] = cells.continent == "Africa"
cells["sub_saharan"] = cells.africa & (cells.region != "North Africa")

# --- climate space -------------------------------------------------------------------------------
use = cells[cells.usable].copy()
use["log_rain"] = np.log10(use.rain_mm_year.clip(lower=10))
VARS = ["log_rain", "tmax_c", "tmin_c"]
lr = use[use.n_landrace > 0]
mu, sd = lr[VARS].mean(), lr[VARS].std(ddof=0)
Z = (use[VARS] - mu) / sd
use[["z_rain", "z_tmax", "z_tmin"]] = Z.values
ZC = ["z_rain", "z_tmax", "z_tmin"]

# principal components and Mahalanobis distance from the centre of the landrace collection
cov = np.cov(use.loc[lr.index, ZC].values, rowvar=False)
eigval, eigvec = np.linalg.eigh(cov)
order = np.argsort(eigval)[::-1]
eigval, eigvec = eigval[order], eigvec[:, order]
pcs = use[ZC].values @ eigvec
use[["pc1", "pc2", "pc3"]] = pcs
use["mahalanobis"] = np.sqrt(((pcs**2) / eigval).sum(axis=1))
R["pca"] = {
    "variance_share": [round(float(v), 3) for v in eigval / eigval.sum()],
    "loadings": {v: [round(float(x), 2) for x in eigvec[i]] for i, v in enumerate(VARS)},
    "standardised_with": {v: {"mean": round(float(mu[v]), 3), "sd": round(float(sd[v]), 3)} for v in VARS},
}
use["arid"] = use.rain_mm_year < ARID_MM

# --- counts --------------------------------------------------------------------------------------
acc = acc.merge(use[["id", "usable"]].rename(columns={"id": "cell_id"}), on="cell_id", how="left")
acc["usable"] = acc.usable.fillna(False).astype(bool)
log = pd.read_csv(ENV / "cleaning-log.csv").set_index("step").n.to_dict()
R["counts"] = {
    **{k: int(v) for k, v in log.items()},
    "cells usable": int(len(use)),
    "cells dropped as water-like": int(cells.water_like.sum()),
    "cells without climate values": int(cells.no_data.sum()),
    "landrace cells usable": int((use.n_landrace > 0).sum()),
    "wild cells usable": int((use.n_wild > 0).sum()),
    "production cells usable": int((use.n_production > 0).sum()),
    "high-input production cells usable": int((use.n_production_hi > 0).sum()),
    "landrace accessions in usable cells": int((acc.usable & (acc.group == "landrace")).sum()),
    "wild accessions in usable cells": int((acc.usable & (acc.group == "wild")).sum()),
    "landrace cells in Africa": int(((use.n_landrace > 0) & use.africa).sum()),
    "landrace cells under %d mm per year" % ARID_MM: int(((use.n_landrace > 0) & use.arid).sum()),
}

# --- envelope summary ----------------------------------------------------------------------------
rows = []
for g, col in [("landrace", "n_landrace"), ("wild", "n_wild"), ("production", "n_production")]:
    d = use[use[col] > 0]
    for v in ["rain_mm_year", "tmax_c", "tmin_c", "tmean_c", "dtr_c"]:
        q = d[v].quantile([0, 0.05, 0.25, 0.5, 0.75, 0.95, 1])
        rows.append([g, v, len(d), *[round(float(x), 2) for x in q]])
env = pd.DataFrame(rows, columns=["group", "variable", "cells", "min", "p05", "p25", "median", "p75", "p95", "max"])
env.to_csv(OUT / "envelope-summary.csv", index=False)

# --- joint extremes, the way Luigi Guarino counted them (Africa, top and bottom 10 per cent) ------
la = use[(use.n_landrace > 0) & use.africa & ~use.arid]
hot, cold = la.tmean_c >= la.tmean_c.quantile(0.9), la.tmean_c <= la.tmean_c.quantile(0.1)
dry, wet = la.rain_mm_year <= la.rain_mm_year.quantile(0.1), la.rain_mm_year >= la.rain_mm_year.quantile(0.9)
jx = []
for name, m in [("hot and dry", hot & dry), ("hot and wet", hot & wet), ("cold and dry", cold & dry), ("cold and wet", cold & wet)]:
    d = la[m]
    jx.append([name, int(m.sum()), int(d.n_landrace.sum()), ", ".join(d.country.value_counts().head(4).index.astype(str))])
jx = pd.DataFrame(jx, columns=["corner", "cells", "accessions", "main_countries"])
jx.to_csv(OUT / "joint-extremes.csv", index=False)
R["africa_extremes"] = {
    "cells": int(len(la)),
    "accessions": int(la.n_landrace.sum()),
    "hottest_days": la.loc[la.tmax_c.idxmax(), ["country", "lat", "lon", "tmean_c", "tmax_c", "rain_mm_year"]].to_dict(),
    "coldest_nights": la.loc[la.tmin_c.idxmin(), ["country", "lat", "lon", "tmean_c", "tmin_c", "rain_mm_year"]].to_dict(),
    "highest_mean": la.loc[la.tmean_c.idxmax(), ["country", "lat", "lon", "tmean_c", "dtr_c", "rain_mm_year"]].to_dict(),
    "lowest_mean": la.loc[la.tmean_c.idxmin(), ["country", "lat", "lon", "tmean_c", "dtr_c", "rain_mm_year"]].to_dict(),
    "wettest": la.loc[la.rain_mm_year.idxmax(), ["country", "lat", "lon", "tmean_c", "rain_mm_year"]].to_dict(),
    "driest": la.loc[la.rain_mm_year.idxmin(), ["country", "lat", "lon", "tmean_c", "rain_mm_year"]].to_dict(),
    "corners": jx.set_index("corner")[["cells", "accessions"]].to_dict("index"),
}

# --- gap analysis --------------------------------------------------------------------------------
lrz = use[use.n_landrace > 0]
tree_lr = cKDTree(lrz[ZC].values)
d_in, _ = tree_lr.query(lrz[ZC].values, k=2)             # nearest other landrace cell
threshold = float(np.quantile(d_in[:, 1], GAP_QUANTILE))
prod = use[use.n_production > 0].copy()
d, j = tree_lr.query(prod[ZC].values, k=1)
prod["d_collection"] = d
prod["nearest_cell"] = lrz.id.values[j]
prod["nearest_country"] = lrz.country.values[j]
for v in ["rain_mm_year", "tmax_c", "tmin_c", "lat", "lon"]:
    prod["nearest_" + v] = lrz[v].values[j]


def haversine(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(np.radians(lon2 - lon1) / 2) ** 2
    return 6371 * 2 * np.arcsin(np.sqrt(a))


prod["nearest_km"] = haversine(prod.lat, prod.lon, prod.nearest_lat, prod.nearest_lon).round(0)
prod["gap"] = prod.d_collection > threshold
# what drives a gap: the standardised variable with the largest difference from the nearest collection cell
diff = prod[ZC].values - lrz[ZC].values[j]
names = np.array(["rainfall", "day temperature", "night temperature"])
sign = np.where(diff[np.arange(len(diff)), np.abs(diff).argmax(axis=1)] > 0, "higher ", "lower ")
prod["main_difference"] = [s + n for s, n in zip(sign, names[np.abs(diff).argmax(axis=1)])]
# outside the range of the collection altogether
lo, hi = lrz[["rain_mm_year", "tmax_c", "tmin_c"]].min(), lrz[["rain_mm_year", "tmax_c", "tmin_c"]].max()
prod["outside_range"] = (
    (prod.rain_mm_year < lo.rain_mm_year) | (prod.rain_mm_year > hi.rain_mm_year)
    | (prod.tmax_c < lo.tmax_c) | (prod.tmax_c > hi.tmax_c) | (prod.tmin_c < lo.tmin_c) | (prod.tmin_c > hi.tmin_c)
)
# same with wild cowpea added to the collection
both = use[(use.n_landrace > 0) | (use.n_wild > 0)]
d2, j2 = cKDTree(both[ZC].values).query(prod[ZC].values, k=1)
prod["d_collection_with_wild"] = d2
prod["gap_with_wild"] = d2 > threshold
keep = ["id", "lat", "lon", "country", "region", "rain_mm_year", "tmax_c", "tmin_c", "d_collection", "gap",
        "main_difference", "outside_range", "nearest_cell", "nearest_country", "nearest_km", "nearest_rain_mm_year",
        "nearest_tmax_c", "nearest_tmin_c", "d_collection_with_wild", "gap_with_wild"]
prod[keep].sort_values("d_collection", ascending=False).to_csv(OUT / "production-gaps.csv", index=False, float_format="%.3f")

gs = prod.groupby("region").agg(production_cells=("gap", "size"), gaps=("gap", "sum"), median_distance=("d_collection", "median"),
                                median_km_to_nearest=("nearest_km", "median")).reset_index()
gs["gap_share_pct"] = (100 * gs.gaps / gs.production_cells).round(1)
tot = pd.DataFrame([["All regions", len(prod), int(prod.gap.sum()), prod.d_collection.median(), prod.nearest_km.median(),
                     round(100 * prod.gap.mean(), 1)]], columns=gs.columns)
gs = pd.concat([gs.sort_values("production_cells", ascending=False), tot], ignore_index=True)
gs.to_csv(OUT / "gap-summary.csv", index=False, float_format="%.3f")
drivers = prod[prod.gap].main_difference.value_counts()
R["gaps"] = {
    "threshold": round(threshold, 3),
    "threshold_rule": f"{int(GAP_QUANTILE * 100)}th percentile of the distance from each landrace cell to its nearest other landrace cell",
    "production_cells": int(len(prod)),
    "gap_cells": int(prod.gap.sum()),
    "gap_share_pct": round(100 * float(prod.gap.mean()), 1),
    "gap_cells_with_wild": int(prod.gap_with_wild.sum()),
    "gaps_closed_by_wild": int((prod.gap & ~prod.gap_with_wild).sum()),
    "outside_range_cells": int(prod.outside_range.sum()),
    "median_distance": round(float(prod.d_collection.median()), 3),
    "share_within_half_threshold_pct": round(100 * float((prod.d_collection < threshold / 2).mean()), 1),
    "median_km_to_climate_nearest": float(prod.nearest_km.median()),
    "share_nearest_over_500km_pct": round(100 * float((prod.nearest_km > 500).mean()), 1),
    "drivers": {k: int(v) for k, v in drivers.items()},
    "gap_countries": {str(k): int(v) for k, v in prod[prod.gap].country.value_counts().head(10).items()},
    "by_region": gs.set_index("region")[["production_cells", "gaps", "gap_share_pct"]].to_dict("index"),
}
R["production_countries"] = {str(k): int(v) for k, v in prod.country.value_counts().head(12).items()}
# the second production set (rainfed high-input layer of MapSPAM, the sample drawn in 2024), same threshold
hi = use[use.n_production_hi > 0]
d_hi, _ = tree_lr.query(hi[ZC].values, k=1)
R["high_input_set"] = {
    "cells": int(len(hi)),
    "gap_cells": int((d_hi > threshold).sum()),
    "gap_share_pct": round(100 * float((d_hi > threshold).mean()), 1),
    "countries": {str(k): int(v) for k, v in hi.country.value_counts().head(8).items()},
    "gap_countries": {str(k): int(v) for k, v in hi[d_hi > threshold].country.value_counts().head(8).items()},
}
use.loc[hi.index, "d_collection_hi"] = d_hi
# a bootstrap of the gap share, resampling production cells
rng = np.random.default_rng(SEED)
boot = [prod.gap.values[rng.integers(0, len(prod), len(prod))].mean() for _ in range(2000)]
R["gaps"]["gap_share_ci95_pct"] = [round(100 * float(np.quantile(boot, q)), 1) for q in (0.025, 0.975)]
R["gaps"]["sensitivity"] = {f"p{int(q * 100)}": {"threshold": round(float(np.quantile(d_in[:, 1], q)), 3),
                                               "gap_share_pct": round(100 * float((prod.d_collection > np.quantile(d_in[:, 1], q)).mean()), 1)}
                            for q in (0.90, 0.95, 0.99)}
# how far away is the nearest collection cell with a matching climate (distance under the threshold)
match_km = []
lr_lat, lr_lon, lr_z = lrz.lat.values, lrz.lon.values, lrz[ZC].values
for la_, lo_, z in zip(prod.lat.values, prod.lon.values, prod[ZC].values):
    ok = np.sqrt(((lr_z - z) ** 2).sum(1)) <= threshold
    match_km.append(float(haversine(la_, lo_, lr_lat[ok], lr_lon[ok]).min()) if ok.any() else np.nan)
prod["match_km"] = np.round(match_km, 0)
R["gaps"]["local"] = {
    "median_km_to_matching_accession": float(np.nanmedian(match_km)),
    "share_matching_within_100km_pct": round(100 * float((prod.match_km <= 100).mean()), 1),
    "share_matching_within_500km_pct": round(100 * float((prod.match_km <= 500).mean()), 1),
    "share_matching_only_beyond_500km_pct": round(100 * float((prod.match_km > 500).mean()), 1),
    "far_match_countries": {str(k): int(v) for k, v in prod[prod.match_km > 500].country.value_counts().head(8).items()},
}
prod[["id", "match_km"]].merge(pd.read_csv(OUT / "production-gaps.csv", dtype={"id": str}), on="id") \
    .sort_values("d_collection", ascending=False).to_csv(OUT / "production-gaps.csv", index=False, float_format="%.3f")

# --- what the wild relatives add -----------------------------------------------------------------
wild = use[use.n_wild > 0].copy()
dw, jw = tree_lr.query(wild[ZC].values, k=1)
wild["d_landrace"] = dw
wild["beyond_landraces"] = dw > threshold
taxa = acc[acc.group == "wild"].groupby("cell_id").taxon.agg(lambda s: "; ".join(sorted(set(s))))
wild["taxa"] = wild.id.map(taxa)
wild[["id", "lat", "lon", "country", "region", "n_wild", "taxa", "rain_mm_year", "tmax_c", "tmin_c", "d_landrace", "beyond_landraces"]] \
    .sort_values("d_landrace", ascending=False).to_csv(OUT / "wild-contribution.csv", index=False, float_format="%.3f")
R["wild"] = {
    "cells": int(len(wild)),
    "cells_beyond_landrace_envelope": int(wild.beyond_landraces.sum()),
    "share_beyond_pct": round(100 * float(wild.beyond_landraces.mean()), 1),
    "cells_beyond_in_sub_saharan_africa": int((wild.beyond_landraces & wild.sub_saharan).sum()),
    "cells_beyond_outside_native_range": int((wild.beyond_landraces & ~wild.sub_saharan).sum()),
    "beyond_countries": {str(k): int(v) for k, v in wild[wild.beyond_landraces].country.value_counts().head(8).items()},
    "range": {v: [round(float(wild[v].min()), 1), round(float(wild[v].max()), 1)] for v in ["rain_mm_year", "tmax_c", "tmin_c"]},
    "landrace_range": {v: [round(float(lrz[v].min()), 1), round(float(lrz[v].max()), 1)] for v in ["rain_mm_year", "tmax_c", "tmin_c"]},
}

# --- collection cells far from any production cell (climates held but not sampled as production) --
dp, _ = cKDTree(prod[ZC].values).query(lrz[ZC].values, k=1)
dpp, _ = cKDTree(prod[ZC].values).query(prod[ZC].values, k=2)
thr_prod = float(np.quantile(dpp[:, 1], GAP_QUANTILE))
use.loc[lrz.index, "d_production"] = dp
beyond = dp > thr_prod
R["collection_beyond_production"] = {
    "threshold": round(thr_prod, 3),
    "landrace_cells": int(beyond.sum()),
    "share_pct": round(100 * float(beyond.mean()), 1),
    "accessions": int(lrz.n_landrace[beyond].sum()),
    "colder_nights_than_any_production_cell": int((lrz.tmin_c < prod.tmin_c.min()).sum()),
    "wetter_than_any_production_cell": int((lrz.rain_mm_year > prod.rain_mm_year.max()).sum()),
    "hotter_days_than_any_production_cell": int((lrz.tmax_c > prod.tmax_c.max()).sum()),
}

# --- shortlist -----------------------------------------------------------------------------------
cand = lrz[~lrz.arid].copy()
cz = cand[ZC].values
# isolation inside the collection: a lone cell far from every other one deserves a coordinate check
dk, _ = cKDTree(cz).query(cz, k=2)
cand["isolated"] = (dk[:, 1] > threshold) & (cand.n_landrace.values == 1)
iso = cand[cand.isolated].merge(acc[acc.group == "landrace"][["cell_id", "database_id", "source_db"]], left_on="id", right_on="cell_id")
iso[["database_id", "source_db", "lat", "lon", "country", "region", "rain_mm_year", "tmax_c", "tmin_c", "mahalanobis"]] \
    .sort_values("mahalanobis", ascending=False).to_csv(OUT / "isolated-accessions-to-check.csv", index=False, float_format="%.2f")
R["isolated"] = {"accessions": int(len(iso)), "countries": {str(k): int(v) for k, v in iso.country.value_counts().head(8).items()}}
cand = cand[~cand.isolated].copy()          # the shortlist draws only on cells that another accession or cell supports
cz = cand[ZC].values
chosen, role = [], {}
# (a) accessions that face the gaps: cluster the gap cells, take the collection cell nearest to each cluster centre
gapz = prod.loc[prod.gap, ZC].values
if len(gapz):
    k = min(N_GAP_FACING, len(gapz))
    centres = gapz[rng.choice(len(gapz), k, replace=False)]
    for _ in range(50):                                     # plain k-means
        lab = ((gapz[:, None, :] - centres[None]) ** 2).sum(-1).argmin(1)
        centres = np.array([gapz[lab == i].mean(0) if (lab == i).any() else centres[i] for i in range(k)])
    for i in np.argsort(-np.bincount(lab, minlength=k)):
        idx = int(cKDTree(cz).query(centres[i], k=1)[1])
        cid = cand.id.values[idx]
        if cid not in chosen:
            chosen.append(cid)
            role[cid] = f"faces a gap ({int((lab == i).sum())} production cells)"
# (b) coverage of the envelope: farthest-point selection, starting from the cell nearest to the centre
start = cand.id.values[int(np.argmin((cz**2).sum(1)))]
if start not in chosen:
    chosen.append(start)
    role[start] = "centre of the envelope"
pos = {c: i for i, c in enumerate(cand.id.values)}
dmin = np.min(np.stack([np.sqrt(((cz - cz[pos[c]]) ** 2).sum(1)) for c in chosen]), axis=0)
while len(chosen) < N_SHORTLIST:
    i = int(np.argmax(dmin))
    cid = cand.id.values[i]
    chosen.append(cid)
    role[cid] = "edge of the envelope" if cand.mahalanobis.values[i] > cand.mahalanobis.quantile(0.9) else "inside the envelope"
    dmin = np.minimum(dmin, np.sqrt(((cz - cz[i]) ** 2).sum(1)))
R["shortlist_coverage"] = {
    "max_distance_to_a_selected_cell": round(float(dmin.max()), 3),
    "median_distance_to_a_selected_cell": round(float(np.median(dmin)), 3),
}

a = acc[(acc.group == "landrace") & acc.cell_id.isin(chosen)].copy()
a["pref"] = a.source_db.map({s: i for i, s in enumerate(SOURCE_ORDER)}).fillna(99)
pick = a.sort_values(["cell_id", "pref", "database_id"]).groupby("cell_id").first().reset_index()
pick["others_in_cell"] = pick.cell_id.map(a.groupby("cell_id").size()) - 1
sl = pick.merge(cand[["id", "country", "region", "rain_mm_year", "tmax_c", "tmin_c", "tmean_c", "mahalanobis", "isolated"]],
                left_on="cell_id", right_on="id")
sl["role"] = sl.cell_id.map(role)
sl["order"] = sl.cell_id.map({c: i + 1 for i, c in enumerate(chosen)})
sl = sl.sort_values("order")[["order", "database_id", "source_db", "lat", "lon", "country", "region", "role", "rain_mm_year",
                              "tmax_c", "tmin_c", "tmean_c", "mahalanobis", "others_in_cell", "cell_id"]]
sl.to_csv(OUT / "shortlist-50.csv", index=False, float_format="%.2f")
R["shortlist"] = {
    "n": int(len(sl)),
    "roles": {k.split(" (")[0]: int(v) for k, v in sl.role.str.replace(r" \(.*", "", regex=True).value_counts().items()},
    "regions": {k: int(v) for k, v in sl.region.value_counts().items()},
    "countries": int(sl.country.nunique()),
    "africa": int(sl.region.str.contains("Africa").sum()),
    "range": {v: [round(float(sl[v].min()), 1), round(float(sl[v].max()), 1)] for v in ["rain_mm_year", "tmax_c", "tmin_c"]},
}

# --- cells table ---------------------------------------------------------------------------------
use["d_collection"] = np.nan
use.loc[prod.index, "d_collection"] = prod.d_collection
use.loc[prod.index, "gap"] = prod.gap
use["in_shortlist"] = use.id.isin(chosen)
use["isolated"] = use.id.isin(iso.id)
allc = cells.merge(use[["id", "log_rain", *ZC, "pc1", "pc2", "pc3", "mahalanobis", "arid", "d_collection", "gap", "d_collection_hi", "d_production",
                        "in_shortlist", "isolated"]], on="id", how="left")
allc.to_csv(OUT / "cells.csv", index=False, float_format="%.4f")

R["settings"] = {"arid_mm_per_year": ARID_MM, "gap_quantile": GAP_QUANTILE, "seed": SEED, "variables": VARS,
                 "source_preference": SOURCE_ORDER}
R["envelope"] = {g: {v: env[(env.group == g) & (env.variable == v)][["min", "p05", "median", "p95", "max"]].iloc[0].to_dict()
                     for v in ["rain_mm_year", "tmax_c", "tmin_c"]} for g in ["landrace", "wild", "production"]}


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return round(float(o), 3)
    if isinstance(o, (np.integer,)):
        return int(o)
    return o


(OUT / "results.json").write_text(json.dumps(clean(R), indent=2, ensure_ascii=False))
print(json.dumps(clean(R), indent=1, ensure_ascii=False))
print(env.to_string(index=False))
print(jx.to_string(index=False))
print(gs.round(2).to_string(index=False))
print(sl.drop(columns=["cell_id"]).round(1).to_string(index=False))
