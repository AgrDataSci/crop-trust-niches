"""Step 1. Build the grid cells to characterise.

Reads the cowpea landrace records, the wild cowpea records and the cowpea
production points that are already in data/, cleans them, and writes

    data/environment/cowpea/accessions.csv   one row per accession kept, with its cell id
    data/environment/cowpea/cells.csv        one row per 0.05 degree cell, with what it holds
    data/environment/cowpea/requests/*.json  the cells in batches of 200, as the environment-data
                                             server takes them (id, lat, lon)

Run from the repository root:  python script/cowpea-envelope/01-build-cells.py
"""

import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CROP, DATA, ENV, N_PRODUCTION, SEED, SHARED_COORD, SPAM_CODE, cell_centre

ENV.mkdir(parents=True, exist_ok=True)
(ENV / "requests").mkdir(exist_ok=True)
log = []

# --- landraces -----------------------------------------------------------------------------------
lr = pd.read_csv(DATA / "landrace-processed" / f"{CROP}.csv")
lr = lr.rename(columns={"Latitude": "lat", "Longitude": "lon"})[["database_id", "source_db", "ensemble", "lat", "lon"]]
lr["group"] = "landrace"
lr["taxon"] = "Vigna unguiculata (cultivated)"
log.append(("landrace records in file", len(lr)))
per_coord = lr.groupby(["lat", "lon"])["database_id"].transform("size")
lr["n_same_coord"] = per_coord
shared = lr[per_coord >= SHARED_COORD]
log.append((f"landrace coordinates with {SHARED_COORD} or more accessions", shared[["lat", "lon"]].drop_duplicates().shape[0]))
log.append(("landrace records on those coordinates, dropped", len(shared)))
lr = lr[per_coord < SHARED_COORD].copy()
log.append(("landrace records kept", len(lr)))

# --- wild relatives, primary genepool only -------------------------------------------------------
cw = pd.read_csv(DATA / "cwr-processed" / f"{CROP}.csv", na_values=["\\N"], low_memory=False)
log.append(("wild relative records in file", len(cw)))
log.append(("of which Vigna radiata (mung bean) or V. vexillata, not cowpea genepool", int((cw.concept_level != "Primary").sum())))
cw = cw[(cw.concept_level == "Primary") & (cw.hascoord == "YES")].copy()
cw["lat"] = pd.to_numeric(cw.final_lat, errors="coerce")
cw["lon"] = pd.to_numeric(cw.final_lon, errors="coerce")
cw = cw.dropna(subset=["lat", "lon"])
cw = cw[cw.lat.between(-90, 90) & cw.lon.between(-180, 180)]
cw["database_id"] = "cwr_" + cw["id"].astype(str)
cw["source_db"] = cw["provider_institute_id"].fillna("unknown")
cw["ensemble"] = ""
cw["group"] = "wild"
cw["taxon"] = cw.taxon_final.str.replace("_", " ")
cw["n_same_coord"] = cw.groupby(["lat", "lon"])["database_id"].transform("size")
log.append(("wild Vigna unguiculata records with coordinates, kept", len(cw)))

acc = pd.concat([lr, cw[lr.columns]], ignore_index=True)
acc["cell_lat"] = cell_centre(acc.lat)
acc["cell_lon"] = cell_centre(acc.lon)

# --- production points ---------------------------------------------------------------------------
# Two files in data/ describe where cowpea is grown, both made in 2024 from MapSPAM 2010 v2.0.
# spam-crop-presence.csv: 2,000 pixels per crop drawn at random among pixels with 500 ha or more of
#   harvested area, all production systems together (script/01.2-spam-presence-coords.R).
# spam-production-areas-sampled-points.csv: 10,000 pixels per crop drawn with probability by harvested
#   area. Its content fits the rainfed high-input layer (script/05-sample-crop-production-areas.R reads
#   *_H.tif). For cowpea it leaves out Nigeria almost entirely, so it is kept here as a second set only.
pres = pd.read_csv(DATA / "spam-crop-presence.csv")
pres = pres[pres.crop == SPAM_CODE].rename(columns={"y": "lat", "x": "lon"})
log.append(("production pixels in spam-crop-presence.csv (500 ha or more, all systems)", len(pres)))
pres = pres.sample(N_PRODUCTION, random_state=SEED)
pres["cell_lat"] = cell_centre(pres.lat)
pres["cell_lon"] = cell_centre(pres.lon)
log.append(("production pixels drawn for this analysis", len(pres)))

sp = pd.read_csv(DATA / "spam-production-areas-sampled-points.csv")
sp = sp[sp.crop == SPAM_CODE].rename(columns={"y": "lat", "x": "lon"})
log.append(("pixels in spam-production-areas-sampled-points.csv (rainfed high-input layer)", len(sp)))
sp = sp.sample(N_PRODUCTION, random_state=SEED)
sp["cell_lat"] = cell_centre(sp.lat)
sp["cell_lon"] = cell_centre(sp.lon)
log.append(("rainfed high-input pixels drawn as a second set", len(sp)))

# --- cells ---------------------------------------------------------------------------------------
# Identifiers c1 to c4841 are the cells of the accessions and of the high-input set, sorted by latitude and
# longitude. Cells that only the presence set holds follow from c4842, so identifiers stay stable.
key = ["cell_lat", "cell_lon"]
cells = (
    acc.groupby(key)
    .agg(n_landrace=("group", lambda s: int((s == "landrace").sum())), n_wild=("group", lambda s: int((s == "wild").sum())))
    .reset_index()
)
hi = sp.groupby(key).agg(n_production_hi=("lat", "size"), spam_harvest_ha=("spam_harvest", "mean")).reset_index()
cells = cells.merge(hi, on=key, how="outer").sort_values(key).reset_index(drop=True)
cells.insert(0, "id", ["c" + str(i + 1) for i in range(len(cells))])
pr = pres.groupby(key).agg(n_production=("lat", "size")).reset_index()
cells = cells.merge(pr, on=key, how="outer")
new = cells.id.isna()
cells = pd.concat([cells[~new], cells[new].sort_values(key)], ignore_index=True)
n_base = int((~new).sum())
cells.loc[cells.id.isna(), "id"] = ["c" + str(n_base + i + 1) for i in range(int(new.sum()))]
for c in ("n_landrace", "n_wild", "n_production", "n_production_hi"):
    cells[c] = cells[c].fillna(0).astype(int)
cells = cells.rename(columns={"cell_lat": "lat", "cell_lon": "lon"})
acc = acc.merge(cells[["id", "lat", "lon"]].rename(columns={"id": "cell_id", "lat": "cell_lat", "lon": "cell_lon"}), on=key)

log += [
    ("cells with landraces", int((cells.n_landrace > 0).sum())),
    ("cells with wild cowpea", int((cells.n_wild > 0).sum())),
    ("cells with production pixels", int((cells.n_production > 0).sum())),
    ("cells with rainfed high-input pixels", int((cells.n_production_hi > 0).sum())),
    ("cells in total", len(cells)),
]

acc.to_csv(ENV / "accessions.csv", index=False)
cells.to_csv(ENV / "cells.csv", index=False)

# batches of 200, the server's limit per call. Production cells also go to a second list for the early period.
for old in (ENV / "requests").glob("*.json"):
    old.unlink()


def batches(df, stem):
    n = 0
    for i in range(0, len(df), 200):
        n += 1
        pts = [{"id": r.id, "lat": float(r.lat), "lon": float(r.lon)} for r in df.iloc[i : i + 200].itertuples()]
        (ENV / "requests" / f"{stem}-{n:02d}.json").write_text(json.dumps(pts, separators=(",", ":")))
    return n


log.append(("request batches, cells c1 to c%d" % n_base, batches(cells.iloc[:n_base], "all")))
log.append(("request batches, cells from c%d" % (n_base + 1), batches(cells.iloc[n_base:], "extra")))
pd.DataFrame(log, columns=["step", "n"]).to_csv(ENV / "cleaning-log.csv", index=False)
print(pd.DataFrame(log, columns=["step", "n"]).to_string(index=False))
