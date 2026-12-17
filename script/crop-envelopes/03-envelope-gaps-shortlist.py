"""Step 3. For every crop: climate envelope of the collection, gaps against production areas, and a shortlist.

Reads data/environment/all-crops/ (cells, membership, accessions, climate) and writes, per crop, to
output/crop-envelopes/<crop>/

    cells.csv               every usable cell of the crop with climate, standardised values, country and distances
    envelope-summary.csv    quantiles of rainfall and temperature by group (landrace, wild, production)
    production-gaps.csv     each production cell, its nearest collection cell in climate space, gap or not
    wild-contribution.csv   what the wild relatives add to the landrace envelope
    shortlist-50.csv        fifty accessions chosen to cover the envelope and face the gaps
    isolated-accessions-to-check.csv  lone accessions far from every other one in climate, for a coordinate check
    results.json            the numbers quoted on the website

and output/crop-envelopes/summary.csv with one row per crop.

    python script/crop-envelopes/03-envelope-gaps-shortlist.py            all crops
    python script/crop-envelopes/03-envelope-gaps-shortlist.py cowpea     one crop
"""

import json
import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ARID_MM, CROPS, DATA, ENV, GAP_QUANTILE, N_SHORTLIST, OUT, SEASON_MONTHS, SEED

N_GAP_FACING = 10      # shortlist places reserved for accessions nearest to the production gaps
VARS = ["log_rain", "tmax_c", "tmin_c"]
SVARS = ["log_season_rain", "season_tmax_c", "season_tmin_c"]
ZC = ["z_rain", "z_tmax", "z_tmin"]
RAW = ["rain_mm_year", "tmax_c", "tmin_c"]


def haversine(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(np.radians(lon2 - lon1) / 2) ** 2
    return 6371 * 2 * np.arcsin(np.sqrt(a))


def clean(o):
    if isinstance(o, dict):
        return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else round(float(o), 3)
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.bool_,)):
        return bool(o)
    return o


def top(s, k=8):
    return {str(a): int(b) for a, b in s.value_counts().head(k).items()}


def add_geography(cells):
    """Country and region of each cell, from the border file in data/world-map."""
    world = gpd.read_file(DATA / "world-map" / "world_borders_adm0.shp").to_crs(4326)[["NAME", "CONTINENT", "SUBREGION", "geometry"]]
    pts = gpd.GeoDataFrame(cells[["id"]], geometry=gpd.points_from_xy(cells.lon, cells.lat), crs=4326)
    joined = gpd.sjoin(pts, world, how="left", predicate="within")
    joined = joined[~joined.index.duplicated()]
    miss = joined.NAME.isna()
    if miss.any():   # cells just off the coastline of the border file take the nearest country within about 50 km
        eq = "EPSG:8857"
        near = gpd.sjoin_nearest(pts[miss.values].to_crs(eq), world.to_crs(eq), how="left", max_distance=50_000)
        near = near[~near.index.duplicated()]
        for c in ["NAME", "CONTINENT", "SUBREGION"]:
            joined.loc[miss, c] = near[c].reindex(joined.index[miss]).values
    africa = {"Western Africa": "West Africa", "Eastern Africa": "East Africa", "Middle Africa": "Central Africa",
              "Southern Africa": "Southern Africa", "Northern Africa": "North Africa"}
    asia = {"Southern Asia": "South Asia", "South-Eastern Asia": "Southeast Asia", "Eastern Asia": "East Asia",
            "Western Asia": "West Asia", "Central Asia": "Central Asia"}
    other = {"North America": "North and Central America", "South America": "South America", "Europe": "Europe", "Oceania": "Oceania"}
    cells["country"] = joined.NAME.values
    cells["region"] = [africa.get(s, asia.get(s, other.get(c, "Unassigned"))) for s, c in zip(joined.SUBREGION, joined.CONTINENT)]
    return cells


def gap_share(use, variables):
    """Share of production cells farther from every landrace cell than the collection's own spacing, in a given climate space."""
    lr, pr = use[use.n_landrace > 0], use[use.n_production > 0]
    z = (use[variables] - lr[variables].mean()) / lr[variables].std(ddof=0)
    tree = cKDTree(z.loc[lr.index].values)
    thr = float(np.quantile(tree.query(z.loc[lr.index].values, k=2)[0][:, 1], GAP_QUANTILE))
    d = tree.query(z.loc[pr.index].values, k=1)[0]
    return thr, d


def analyse(slug, climate, membership, log):
    c = CROPS.loc[slug]
    out = OUT / slug
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    R = {"crop": {"slug": slug, "name": c["name"], "species": c.species, "wild_level": c.wild_level.lower(), "has_production": bool(c.spam)}}
    acc = pd.read_csv(ENV / "accessions" / f"{slug}.csv.gz", dtype={"cell_id": str}, low_memory=False)
    cells = membership[membership.crop == slug].drop(columns="crop").merge(climate, left_on="cell_id", right_on="id").drop(columns="cell_id")
    use = cells[cells.usable].copy().reset_index(drop=True)
    use["tmean_c"] = (use.tmax_c + use.tmin_c) / 2
    use["log_rain"] = np.log10(use.rain_mm_year.clip(lower=10))
    use["log_season_rain"] = np.log10(use.season_rain_mm.clip(lower=10))
    lr = use[use.n_landrace > 0]
    mu, sd = lr[VARS].mean(), lr[VARS].std(ddof=0)
    use[ZC] = ((use[VARS] - mu) / sd).values

    # principal components and Mahalanobis distance from the centre of the landrace collection
    eigval, eigvec = np.linalg.eigh(np.cov(use.loc[lr.index, ZC].values, rowvar=False))
    order = np.argsort(eigval)[::-1]
    eigval, eigvec = eigval[order], eigvec[:, order]
    pcs = use[ZC].values @ eigvec
    use[["pc1", "pc2", "pc3"]] = pcs
    use["mahalanobis"] = np.sqrt(((pcs**2) / eigval).sum(axis=1))
    use["arid"] = use.rain_mm_year < ARID_MM
    R["pca"] = {"variance_share": [float(v) for v in eigval / eigval.sum()],
                "standardised_with": {v: {"mean": float(mu[v]), "sd": float(sd[v])} for v in VARS}}

    acc = acc.merge(use[["id"]].assign(usable=True).rename(columns={"id": "cell_id"}), on="cell_id", how="left")
    acc["usable"] = acc.usable.fillna(False).astype(bool)
    lg = log[log.crop == slug].set_index("step").n.to_dict()
    R["counts"] = {
        **{k: int(v) for k, v in lg.items()},
        "cells of the crop": int(len(cells)), "cells usable": int(len(use)),
        "cells dropped as water-like": int(cells.water_like.sum()),
        "cells without all climate values": int((~cells.usable & ~cells.water_like).sum()),
        "landrace cells usable": int((use.n_landrace > 0).sum()), "wild cells usable": int((use.n_wild > 0).sum()),
        "production cells usable": int((use.n_production > 0).sum()),
        "landrace accessions in usable cells": int((acc.usable & (acc.group == "landrace")).sum()),
        "wild accessions in usable cells": int((acc.usable & (acc.group == "wild")).sum()),
        "landrace cells under %d mm per year" % ARID_MM: int(((use.n_landrace > 0) & use.arid).sum()),
    }
    R["landrace_countries"] = top(lr.country, 6)
    R["wild_taxa"] = top(acc[(acc.group == "wild") & acc.usable].taxon, 6)

    rows = []
    for g in ("landrace", "wild", "production"):
        d = use[use[f"n_{g}"] > 0]
        for v in RAW + ["tmean_c", "season_rain_mm", "season_tmax_c", "season_tmin_c", "season_rain_share_pct", "rain_cv_pct"]:
            if len(d):
                rows.append([g, v, len(d), *[round(float(x), 2) for x in d[v].quantile([0, 0.05, 0.25, 0.5, 0.75, 0.95, 1])]])
    env = pd.DataFrame(rows, columns=["group", "variable", "cells", "min", "p05", "p25", "median", "p75", "p95", "max"])
    env.to_csv(out / "envelope-summary.csv", index=False)
    R["envelope"] = {g: {v: env[(env.group == g) & (env.variable == v)][["min", "p05", "median", "p95", "max"]].iloc[0].to_dict()
                         for v in RAW + ["season_rain_mm", "season_rain_share_pct"]} for g in env.group.unique()}

    # --- gap analysis ----------------------------------------------------------------------------
    lrz = use[use.n_landrace > 0]
    tree_lr = cKDTree(lrz[ZC].values)
    d_in = tree_lr.query(lrz[ZC].values, k=2)[0][:, 1]           # nearest other landrace cell
    threshold = float(np.quantile(d_in, GAP_QUANTILE))
    R["threshold"] = threshold
    prod = use[use.n_production > 0].copy()
    if len(prod):
        d, j = tree_lr.query(prod[ZC].values, k=1)
        prod["d_collection"], prod["nearest_cell"], prod["nearest_country"] = d, lrz.id.values[j], lrz.country.values[j]
        for v in RAW + ["lat", "lon"]:
            prod["nearest_" + v] = lrz[v].values[j]
        prod["nearest_km"] = haversine(prod.lat, prod.lon, prod.nearest_lat, prod.nearest_lon).round(0)
        prod["gap"] = prod.d_collection > threshold
        # what drives a gap: the standardised variable with the largest difference from the nearest collection cell
        diff = prod[ZC].values - lrz[ZC].values[j]
        names = np.array(["rainfall", "day temperature", "night temperature"])
        big = np.abs(diff).argmax(axis=1)
        prod["main_difference"] = [("higher " if s > 0 else "lower ") + n for s, n in zip(diff[np.arange(len(diff)), big], names[big])]
        lo, hi = lrz[RAW].min(), lrz[RAW].max()
        prod["outside_range"] = ((prod[RAW] < lo) | (prod[RAW] > hi)).any(axis=1)
        both = use[(use.n_landrace > 0) | (use.n_wild > 0)]
        prod["d_collection_with_wild"] = cKDTree(both[ZC].values).query(prod[ZC].values, k=1)[0]
        prod["gap_with_wild"] = prod.d_collection_with_wild > threshold
        # how far away is the nearest collection cell with a matching climate (distance under the threshold)
        match_km = []
        lr_lat, lr_lon = lrz.lat.values, lrz.lon.values
        for la_, lo_, hits in zip(prod.lat.values, prod.lon.values, tree_lr.query_ball_point(prod[ZC].values, threshold)):
            match_km.append(float(haversine(la_, lo_, lr_lat[hits], lr_lon[hits]).min()) if hits else np.nan)
        prod["match_km"] = np.round(match_km, 0)
        keep = ["id", "lat", "lon", "country", "region", *RAW, "season_rain_mm", "d_collection", "gap", "main_difference", "outside_range",
                "match_km", "nearest_cell", "nearest_country", "nearest_km", "nearest_rain_mm_year", "nearest_tmax_c", "nearest_tmin_c",
                "d_collection_with_wild", "gap_with_wild"]
        prod[keep].sort_values("d_collection", ascending=False).to_csv(out / "production-gaps.csv", index=False, float_format="%.3f")
        gs = prod.groupby("region").agg(production_cells=("gap", "size"), gaps=("gap", "sum")).reset_index()
        gs["gap_share_pct"] = (100 * gs.gaps / gs.production_cells).round(1)
        gc = prod.groupby("country").agg(production_cells=("gap", "size"), gaps=("gap", "sum")).reset_index()
        gc["gap_share_pct"] = (100 * gc.gaps / gc.production_cells).round(1)
        gc.sort_values(["gaps", "production_cells"], ascending=False).to_csv(out / "gaps-by-country.csv", index=False)
        boot = [prod.gap.values[rng.integers(0, len(prod), len(prod))].mean() for _ in range(2000)]
        thr_s, d_s = gap_share(use.dropna(subset=SVARS), SVARS)
        gp = prod[prod.gap]
        R["gaps"] = {
            "production_cells": int(len(prod)), "gap_cells": int(prod.gap.sum()), "gap_share_pct": round(100 * float(prod.gap.mean()), 1),
            "gap_share_ci95_pct": [round(100 * float(np.quantile(boot, q)), 1) for q in (0.025, 0.975)],
            "sensitivity": {f"p{int(q * 100)}": round(100 * float((prod.d_collection > np.quantile(d_in, q)).mean()), 1) for q in (0.90, 0.95, 0.99)},
            "gap_cells_with_wild": int(prod.gap_with_wild.sum()), "gaps_closed_by_wild": int((prod.gap & ~prod.gap_with_wild).sum()),
            "outside_range_cells": int(prod.outside_range.sum()), "median_distance": float(prod.d_collection.median()),
            "share_within_half_threshold_pct": round(100 * float((prod.d_collection < threshold / 2).mean()), 1),
            "drivers": top(gp.main_difference), "gap_countries": top(gp.country, 6),
            "gap_country_shares": {r.country: [int(r.gaps), int(r.production_cells)] for r in gc.sort_values("gaps", ascending=False).head(6).itertuples() if r.gaps},
            "by_region": gs.sort_values("production_cells", ascending=False).set_index("region").to_dict("index"),
            "gap_climate": {v: [float(gp[v].min()), float(gp[v].median()), float(gp[v].max())] for v in RAW} if len(gp) else {},
            "season": {"months": SEASON_MONTHS, "threshold": thr_s, "gap_share_pct": round(100 * float((d_s > thr_s).mean()), 1)},
            "local": {
                "median_km_to_matching_accession": float(np.nanmedian(match_km)) if np.isfinite(match_km).any() else None,
                "share_matching_within_100km_pct": round(100 * float((prod.match_km <= 100).mean()), 1),
                "share_matching_within_500km_pct": round(100 * float((prod.match_km <= 500).mean()), 1),
                "share_matching_only_beyond_500km_pct": round(100 * float((prod.match_km > 500).mean()), 1),
                "far_match_countries": top(prod[prod.match_km > 500].country, 6),
            },
        }
        R["production_countries"] = top(prod.country, 8)
        # collection cells far from any production cell (climates held but not found in the production sample)
        tp = cKDTree(prod[ZC].values)
        thr_prod = float(np.quantile(tp.query(prod[ZC].values, k=2)[0][:, 1], GAP_QUANTILE))
        dp = tp.query(lrz[ZC].values, k=1)[0]
        use.loc[lrz.index, "d_production"] = dp
        R["collection_beyond_production"] = {
            "threshold": thr_prod, "landrace_cells": int((dp > thr_prod).sum()), "share_pct": round(100 * float((dp > thr_prod).mean()), 1),
            "accessions": int(lrz.n_landrace[dp > thr_prod].sum()),
            "colder_nights_than_any_production_cell": int((lrz.tmin_c < prod.tmin_c.min()).sum()),
            "wetter_than_any_production_cell": int((lrz.rain_mm_year > prod.rain_mm_year.max()).sum()),
            "drier_than_any_production_cell": int((lrz.rain_mm_year < prod.rain_mm_year.min()).sum()),
            "hotter_days_than_any_production_cell": int((lrz.tmax_c > prod.tmax_c.max()).sum()),
        }
        use.loc[prod.index, "d_collection"] = prod.d_collection
        use.loc[prod.index, "gap"] = prod.gap

    # --- what the wild relatives add -------------------------------------------------------------
    wild = use[use.n_wild > 0].copy()
    if len(wild):
        wild["d_landrace"] = tree_lr.query(wild[ZC].values, k=1)[0]
        wild["beyond_landraces"] = wild.d_landrace > threshold
        taxa = acc[acc.group == "wild"].groupby("cell_id").taxon.agg(lambda s: "; ".join(sorted(set(s))))
        wild["taxa"] = wild.id.map(taxa)
        wild[["id", "lat", "lon", "country", "region", "n_wild", "taxa", *RAW, "d_landrace", "beyond_landraces"]] \
            .sort_values("d_landrace", ascending=False).to_csv(out / "wild-contribution.csv", index=False, float_format="%.3f")
        R["wild"] = {
            "cells": int(len(wild)), "cells_beyond_landrace_envelope": int(wild.beyond_landraces.sum()),
            "share_beyond_pct": round(100 * float(wild.beyond_landraces.mean()), 1),
            "beyond_countries": top(wild[wild.beyond_landraces].country, 6),
            "range": {v: [float(wild[v].min()), float(wild[v].max())] for v in RAW},
        }
    R["landrace_range"] = {v: [float(lrz[v].min()), float(lrz[v].max())] for v in RAW}

    # --- shortlist -------------------------------------------------------------------------------
    cand = lrz[~lrz.arid].copy()
    cz = cand[ZC].values
    # isolation inside the collection: a lone cell far from every other one deserves a coordinate check
    cand["isolated"] = (cKDTree(cz).query(cz, k=2)[0][:, 1] > threshold) & (cand.n_landrace.values == 1)
    iso = cand[cand.isolated].merge(acc[acc.group == "landrace"][["cell_id", "database_id", "source_db"]], left_on="id", right_on="cell_id")
    iso[["database_id", "source_db", "lat", "lon", "country", "region", *RAW, "mahalanobis"]] \
        .sort_values("mahalanobis", ascending=False).to_csv(out / "isolated-accessions-to-check.csv", index=False, float_format="%.2f")
    R["isolated"] = {"accessions": int(len(iso)), "countries": top(iso.country, 6)}
    cand = cand[~cand.isolated].copy()          # the shortlist draws only on cells that another accession or cell supports
    cz = cand[ZC].values
    tc = cKDTree(cz)
    chosen, role = [], {}
    gapz = prod.loc[prod.gap, ZC].values if len(prod) else np.empty((0, 3))
    if len(gapz):   # (a) accessions that face the gaps: cluster the gap cells, take the collection cell nearest to each centre
        k = min(N_GAP_FACING, len(gapz))
        centres = gapz[rng.choice(len(gapz), k, replace=False)]
        for _ in range(50):                                     # plain k-means
            lab = ((gapz[:, None, :] - centres[None]) ** 2).sum(-1).argmin(1)
            centres = np.array([gapz[lab == i].mean(0) if (lab == i).any() else centres[i] for i in range(k)])
        for i in np.argsort(-np.bincount(lab, minlength=k)):
            cid = cand.id.values[int(tc.query(centres[i], k=1)[1])]
            if cid not in chosen and (lab == i).any():
                chosen.append(cid)
                role[cid] = f"faces a gap ({int((lab == i).sum())} production cells)"
    start = cand.id.values[int(np.argmin((cz**2).sum(1)))]      # (b) coverage: farthest-point selection from the centre
    if start not in chosen:
        chosen.append(start)
        role[start] = "centre of the envelope"
    pos = {cid: i for i, cid in enumerate(cand.id.values)}
    dmin = np.min(np.stack([np.sqrt(((cz - cz[pos[cid]]) ** 2).sum(1)) for cid in chosen]), axis=0)
    edge = cand.mahalanobis.quantile(0.9)
    while len(chosen) < min(N_SHORTLIST, len(cand)):
        i = int(np.argmax(dmin))
        cid = cand.id.values[i]
        chosen.append(cid)
        role[cid] = "edge of the envelope" if cand.mahalanobis.values[i] > edge else "inside the envelope"
        dmin = np.minimum(dmin, np.sqrt(((cz - cz[i]) ** 2).sum(1)))
    a = acc[(acc.group == "landrace") & acc.cell_id.isin(chosen)].copy()
    a["pref"] = (a.source_db.str.lower() == "gbif").astype(int)      # a genebank record comes before an occurrence record
    pick = a.sort_values(["cell_id", "pref", "database_id"]).groupby("cell_id").first().reset_index()
    pick["others_in_cell"] = pick.cell_id.map(a.groupby("cell_id").size()) - 1
    sl = pick.merge(cand[["id", "country", "region", *RAW, "tmean_c", "season_rain_mm", "mahalanobis"]], left_on="cell_id", right_on="id")
    sl["role"] = sl.cell_id.map(role)
    sl["order"] = sl.cell_id.map({cid: i + 1 for i, cid in enumerate(chosen)})
    sl = sl.sort_values("order")[["order", "database_id", "source_db", "lat", "lon", "country", "region", "role", *RAW, "tmean_c",
                                  "season_rain_mm", "mahalanobis", "others_in_cell", "cell_id"]]
    sl.to_csv(out / "shortlist-50.csv", index=False, float_format="%.2f")
    R["shortlist"] = {
        "n": int(len(sl)), "roles": top(sl.role.str.replace(r" \(.*", "", regex=True)), "regions": top(sl.region, 12),
        "countries": int(sl.country.nunique()), "sources": top(sl.source_db),
        "range": {v: [float(sl[v].min()), float(sl[v].max())] for v in RAW},
        "max_distance_to_a_selected_cell": float(dmin.max()),
    }

    use["in_shortlist"] = use.id.isin(chosen)
    use["isolated"] = use.id.isin(iso.id)
    for col in ("d_collection", "gap", "d_production"):
        if col not in use:
            use[col] = np.nan
    use.to_csv(out / "cells.csv", index=False, float_format="%.4f")
    R["settings"] = {"arid_mm_per_year": ARID_MM, "gap_quantile": GAP_QUANTILE, "seed": SEED, "variables": VARS, "season_months": SEASON_MONTHS}
    (out / "results.json").write_text(json.dumps(clean(R), indent=1, ensure_ascii=False))
    return clean(R)


if __name__ == "__main__":
    climate = pd.read_csv(ENV / "climate-2014-2023.csv", dtype={"id": str})
    geo = ENV / "cell-geography.csv"
    if not geo.exists():
        add_geography(climate[["id", "lat", "lon"]].copy())[["id", "country", "region"]].to_csv(geo, index=False)
    climate = climate.merge(pd.read_csv(geo, dtype={"id": str}), on="id")
    membership = pd.read_csv(ENV / "membership.csv", dtype={"cell_id": str})
    log = pd.read_csv(ENV / "cleaning-log.csv")
    todo = sys.argv[1:] or list(CROPS.index)
    for slug in todo:
        R = analyse(slug, climate, membership, log)
        g = R.get("gaps", {})
        print(f"{slug:13s} landrace cells {R['counts']['landrace cells usable']:6d}  threshold {R['threshold']:.3f}  "
              f"gaps {g.get('gap_cells', '-')} of {g.get('production_cells', '-')} ({g.get('gap_share_pct', '-')}%)  season {g.get('season', {}).get('gap_share_pct', '-')}%", flush=True)
    rows = []
    for slug in CROPS.index:
        f = OUT / slug / "results.json"
        if f.exists():
            R = json.loads(f.read_text())
            g, w, cb = R.get("gaps", {}), R.get("wild", {}), R.get("collection_beyond_production", {})
            rows.append({
                "crop": R["crop"]["name"], "slug": slug, "landrace_accessions": R["counts"]["landrace accessions in usable cells"],
                "landrace_cells": R["counts"]["landrace cells usable"], "wild_cells": R["counts"]["wild cells usable"],
                "production_cells": g.get("production_cells"), "gap_cells": g.get("gap_cells"), "gap_share_pct": g.get("gap_share_pct"),
                "gap_share_ci_low": (g.get("gap_share_ci95_pct") or [None, None])[0], "gap_share_ci_high": (g.get("gap_share_ci95_pct") or [None, None])[1],
                "gap_share_season_pct": g.get("season", {}).get("gap_share_pct"), "gaps_closed_by_wild": g.get("gaps_closed_by_wild"),
                "outside_range_cells": g.get("outside_range_cells"), "match_within_100km_pct": g.get("local", {}).get("share_matching_within_100km_pct"),
                "main_gap_country": next(iter(g.get("gap_countries", {})), None), "main_gap_driver": next(iter(g.get("drivers", {})), None),
                "wild_cells_beyond_landraces_pct": w.get("share_beyond_pct"), "collection_beyond_production_pct": cb.get("share_pct"),
                "threshold": R["threshold"], "isolated_accessions": R["isolated"]["accessions"],
            })
    pd.DataFrame(rows).to_csv(OUT / "summary.csv", index=False)
    print(pd.DataFrame(rows).drop(columns=["slug"]).to_string(index=False))
