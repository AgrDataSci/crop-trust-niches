"""Step 1. Build the grid cells to characterise, for every crop.

Reads the landrace records, the wild relative records and the production pixels in data/, cleans them and writes

    data/environment/all-crops/cells.csv               one row per 0.05 degree cell that any crop needs
    data/environment/all-crops/membership.csv          what each cell holds for each crop
    data/environment/all-crops/accessions/<crop>.csv.gz  one row per accession kept, with its cell id
    data/environment/all-crops/cleaning-log.csv        counts at each cleaning step, per crop

Run from the repository root:  python script/crop-envelopes/01-build-cells.py
"""

import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CROPS, DATA, ENV, SHARED_COORD, cell_centre

(ENV / "accessions").mkdir(parents=True, exist_ok=True)
pres = pd.read_csv(DATA / "spam-crop-presence.csv").rename(columns={"y": "lat", "x": "lon"})
log, accs, prods = [], {}, {}

for slug, c in CROPS.iterrows():
    # landraces: drop coordinates shared by many accessions, they are place centroids
    lr = pd.read_csv(DATA / "landrace-processed" / f"{c.file}.csv")
    lr = lr.rename(columns={"Latitude": "lat", "Longitude": "lon"})[["database_id", "source_db", "ensemble", "lat", "lon"]]
    lr = lr.dropna(subset=["lat", "lon"])
    lr["group"], lr["taxon"] = "landrace", c.species
    log.append((slug, "landrace records in file", len(lr)))
    lr["n_same_coord"] = lr.groupby(["lat", "lon"])["database_id"].transform("size")
    shared = lr[lr.n_same_coord >= SHARED_COORD]
    log.append((slug, f"landrace coordinates with {SHARED_COORD} or more accessions", shared[["lat", "lon"]].drop_duplicates().shape[0]))
    log.append((slug, "landrace records on those coordinates, dropped", len(shared)))
    lr = lr[lr.n_same_coord < SHARED_COORD].copy()
    log.append((slug, "landrace records kept", len(lr)))

    # wild relatives: the closest genepool level the file holds, cultivated taxa left out
    cw = pd.read_csv(DATA / "cwr-processed" / f"{c.file}.csv", na_values=["\\N"], low_memory=False)
    log.append((slug, "wild relative records in file", len(cw)))
    log.append((slug, f"wild relative records outside the {c.wild_level.lower()} genepool, left out", int((cw.concept_level != c.wild_level).sum())))
    cw = cw[cw.concept_level == c.wild_level]
    if c.wild_exclude:
        log.append((slug, "records of cultivated taxa in the wild relative file, left out", int(cw.taxon_final.isin(c.wild_exclude).sum())))
        cw = cw[~cw.taxon_final.isin(c.wild_exclude)]
    cw = cw.assign(lat=pd.to_numeric(cw.final_lat, errors="coerce"), lon=pd.to_numeric(cw.final_lon, errors="coerce"))
    cw = cw.dropna(subset=["lat", "lon"])
    cw = cw[cw.lat.between(-90, 90) & cw.lon.between(-180, 180)].copy()
    cw["database_id"] = "cwr_" + cw["id"].astype(str)
    cw["source_db"] = cw["provider_institute_id"].fillna("unknown")
    cw["ensemble"], cw["group"] = "", "wild"
    cw["taxon"] = cw.taxon_final.str.replace("_", " ")
    cw["n_same_coord"] = cw.groupby(["lat", "lon"])["database_id"].transform("size")
    log.append((slug, f"wild relative records kept ({c.wild_level.lower()} genepool, with coordinates)", len(cw)))

    acc = pd.concat([lr, cw[lr.columns]], ignore_index=True)
    acc["cell_lat"], acc["cell_lon"] = cell_centre(acc.lat), cell_centre(acc.lon)
    accs[slug] = acc

    # production: MapSPAM 2010 pixels with 500 ha or more of the crop, all production systems
    if c.spam:
        pr = pres[pres.crop == c.spam].copy()
        pr["cell_lat"], pr["cell_lon"] = cell_centre(pr.lat), cell_centre(pr.lon)
        prods[slug] = pr
        log.append((slug, "production pixels (MapSPAM 2010, 500 ha or more, all systems)", len(pr)))
    else:
        log.append((slug, "production pixels (MapSPAM has no layer for this crop)", 0))

key = ["cell_lat", "cell_lon"]
cells = pd.concat([a[key] for a in accs.values()] + [p[key] for p in prods.values()]).drop_duplicates().sort_values(key).reset_index(drop=True)
cells.insert(0, "id", ["g" + str(i + 1) for i in range(len(cells))])

mem = []
for slug in CROPS.index:
    a = accs[slug].merge(cells, on=key).rename(columns={"id": "cell_id"})
    a.to_csv(ENV / "accessions" / f"{slug}.csv.gz", index=False)
    m = a.groupby("cell_id").agg(n_landrace=("group", lambda s: int((s == "landrace").sum())), n_wild=("group", lambda s: int((s == "wild").sum())))
    if slug in prods:
        p = prods[slug].merge(cells, on=key).groupby("id").size().rename("n_production")
        m = m.join(p, how="outer")
    else:
        m["n_production"] = 0
    m = m.fillna(0).astype(int).reset_index(names="cell_id")
    m.insert(0, "crop", slug)
    mem.append(m)
    for g in ("landrace", "wild", "production"):
        log.append((slug, f"cells with {g}", int((m[f"n_{g}"] > 0).sum())))
mem = pd.concat(mem, ignore_index=True)
log.append(("all", "cells in total", len(cells)))

cells.rename(columns={"cell_lat": "lat", "cell_lon": "lon"}).to_csv(ENV / "cells.csv", index=False)
mem.to_csv(ENV / "membership.csv", index=False)
pd.DataFrame(log, columns=["crop", "step", "n"]).to_csv(ENV / "cleaning-log.csv", index=False)
print(pd.DataFrame(log, columns=["crop", "step", "n"]).pivot_table(index="crop", columns="step", values="n", aggfunc="first").T.to_string())
