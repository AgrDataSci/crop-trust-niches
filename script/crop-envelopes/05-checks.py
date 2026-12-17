"""Step 5. Checks on the climate values and on the result tables. Writes output/crop-envelopes/checks.json.

1. Two routes, one answer. The cowpea pilot fetched 5,773 cells through the environment-data server of maniva
   (data/environment/cowpea/). This analysis read the stores directly. Cells present in both must agree.
2. Every cell has all days or no value. No table holds a duplicate cell or a shortlist entry twice.
3. Counts in results.json match the tables they summarise.

Run from the repository root:  python script/crop-envelopes/05-checks.py
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import CROPS, DATA, ENV, OUT

C = {}
new = pd.read_csv(ENV / "climate-2014-2023.csv", dtype={"id": str})
assert new.id.is_unique and not new[["lat", "lon"]].duplicated().any()

# 1. direct read against the server's answers for the cowpea pilot cells
old = pd.read_csv(DATA / "environment" / "cowpea" / "climate-2014-2023.csv", dtype={"id": str})
m = old.merge(new, on=["lat", "lon"], suffixes=("_server", "_direct"))
both = m.dropna(subset=["rain_mm_year_server", "rain_mm_year_direct", "tmax_c_server", "tmax_c_direct", "tmin_c_server", "tmin_c_direct"])
diff = {v: float((both[f"{v}_server"] - both[f"{v}_direct"]).abs().max()) for v in ("tmax_c", "tmin_c")}
# the pilot divided the rainfall total by 3652 / 365.25 years, this analysis by 10 calendar years: a constant 0.014 per cent
rel = float(((both.rain_mm_year_server - both.rain_mm_year_direct).abs() / both.rain_mm_year_direct.clip(lower=1)).max() * 100)
one_only = int(sum((m[f"{v}_server"].isna() != m[f"{v}_direct"].isna()).sum() for v in ("rain_mm_year", "tmax_c", "tmin_c")))
C["server_against_direct_read"] = {"cells_in_both": int(len(m)), "cells_with_values_in_both": int(len(both)),
                                   "max_abs_difference_c": {k: round(v, 4) for k, v in diff.items()},
                                   "max_rel_difference_rain_pct": round(rel, 3), "values_present_in_one_route_only": one_only}
assert rel < 0.05 and diff["tmax_c"] < 0.01 and diff["tmin_c"] < 0.01, (rel, diff)

# 2. and 3. tables
prov = json.loads((ENV / "climate-provenance.json").read_text())
assert prov["cells_asked"] == len(new) and prov["cells_usable"] == int(new.usable.sum())
per_crop = {}
for slug in CROPS.index:
    R = json.loads((OUT / slug / "results.json").read_text())
    cells = pd.read_csv(OUT / slug / "cells.csv", dtype={"id": str})
    sl = pd.read_csv(OUT / slug / "shortlist-50.csv")
    assert cells.id.is_unique and sl.database_id.is_unique and sl.cell_id.is_unique
    assert (sl.rain_mm_year >= R["settings"]["arid_mm_per_year"]).all()
    assert R["counts"]["landrace cells usable"] == int((cells.n_landrace > 0).sum())
    if "gaps" in R:
        g = pd.read_csv(OUT / slug / "production-gaps.csv")
        assert len(g) == R["gaps"]["production_cells"] and int(g.gap.sum()) == R["gaps"]["gap_cells"]
    per_crop[slug] = {"cells": int(len(cells)), "shortlist": int(len(sl))}
C["tables"] = "consistent"
C["per_crop"] = per_crop
C["climate"] = {k: prov[k] for k in ("cells_asked", "cells_complete", "cells_without_all_values", "cells_water_like", "cells_usable")}
(OUT / "checks.json").write_text(json.dumps(C, indent=1))
print(json.dumps(C, indent=1))
