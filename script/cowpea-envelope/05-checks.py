"""Step 5. Checks on the data and the results. Stops with an error when one fails.

1. Sixty cells were asked a second time from the environment-data server, in separate calls and under
   other identifiers (data/environment/cowpea/raw-check/). Their values must equal the first answers.
2. Every cell asked for has exactly one answer, and the tables written by step 3 agree with each other.
3. Neighbouring cells must tell a coherent story. Cells that differ strongly from their neighbours are listed.

Writes output/cowpea-envelope/checks.json.
Run from the repository root:  python script/cowpea-envelope/05-checks.py
"""

import io
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ENV, N_SHORTLIST, OUT

C = {}
clim = pd.read_csv(ENV / "climate-2014-2023.csv", dtype={"id": str})

# 1. second request
again = []
for f in sorted((ENV / "raw-check").glob("check-*.txt")):
    body = f.read_text().partition("\n\nid,")[2]
    again.append(pd.read_csv(io.StringIO("id," + body), dtype={"id": str}))
again = pd.concat(again)
again["id"] = "c" + again.id.str[1:]
m = again.merge(clim, on="id")
assert len(m) == len(again), "a re-requested cell is not in the main table"
years = m.days / 365.25
d_rain = (m.precip_mm_sum / years - m.rain_mm_year).abs().max()
d_tmax = (m.tmax_c_mean - m.tmax_c).abs().max()
d_tmin = (m.tmin_c_mean - m.tmin_c).abs().max()
assert d_rain < 0.01 and d_tmax < 0.001 and d_tmin < 0.001, (d_rain, d_tmax, d_tmin)
C["second_request"] = {"cells": int(len(m)), "max_abs_difference": {"rain_mm_year": float(d_rain), "tmax_c": float(d_tmax), "tmin_c": float(d_tmin)}}

# 2. tables agree
cells = pd.read_csv(OUT / "cells.csv", dtype={"id": str})
gaps = pd.read_csv(OUT / "production-gaps.csv", dtype={"id": str})
sl = pd.read_csv(OUT / "shortlist-50.csv")
res = json.loads((OUT / "results.json").read_text())
acc = pd.read_csv(ENV / "accessions.csv", dtype={"cell_id": str})
assert cells.id.is_unique and len(cells) == len(pd.read_csv(ENV / "cells.csv"))
assert len(gaps) == res["gaps"]["production_cells"] == int((cells.usable & (cells.n_production > 0)).sum())
assert int(gaps.gap.sum()) == res["gaps"]["gap_cells"]
assert cells.n_production.sum() == 1000 and cells.n_production_hi.sum() == 1000
assert len(sl) == N_SHORTLIST and sl.database_id.is_unique and sl.cell_id.is_unique
assert sl.database_id.isin(acc.database_id).all()
assert not cells.loc[cells.id.isin(sl.cell_id), "arid"].any()
assert int(acc[acc.group == "landrace"].cell_id.isin(cells.id[cells.usable]).sum()) == res["counts"]["landrace accessions in usable cells"]
C["tables"] = "consistent"

# 3. coherence with neighbours within 0.3 degrees
u = cells[cells.usable].reset_index(drop=True)
tree = cKDTree(u[["lat", "lon"]].values)
rows = []
for i, p in enumerate(u[["lat", "lon"]].values):
    nb = [j for j in tree.query_ball_point(p, 0.3) if j != i]
    if len(nb) >= 2:
        rows.append((u.id[i], u.lat[i], u.lon[i], u.country[i], len(nb), u.tmax_c[i] - u.tmax_c[nb].median(),
                     u.tmin_c[i] - u.tmin_c[nb].median(), u.rain_mm_year[i] / u.rain_mm_year[nb].median()))
nbr = pd.DataFrame(rows, columns=["id", "lat", "lon", "country", "neighbours", "d_tmax", "d_tmin", "rain_ratio"])
odd = nbr[(nbr.d_tmax.abs() > 4) | (nbr.d_tmin.abs() > 4) | (nbr.rain_ratio > 2) | (nbr.rain_ratio < 0.5)]
odd.to_csv(OUT / "cells-unlike-neighbours.csv", index=False, float_format="%.2f")
C["neighbours"] = {
    "cells_compared": int(len(nbr)),
    "sd_of_difference": {"tmax_c": round(float(nbr.d_tmax.std()), 2), "tmin_c": round(float(nbr.d_tmin.std()), 2)},
    "cells_unlike_neighbours": int(len(odd)),
    "all_unlike_cells_confirmed_by_second_request": bool(odd.id.isin(again.id).all()),
}
(OUT / "checks.json").write_text(json.dumps(C, indent=2))
print(json.dumps(C, indent=2))
print(odd.round(2).to_string(index=False))
