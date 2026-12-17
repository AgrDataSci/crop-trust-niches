"""Step 2. Read the answers of the maniva environment layer into one table.

The climate values were fetched through the environment-data server (tool daily_weather,
summary "total", 200 cells per call, period 2014-01-01 to 2023-12-31). Each answer is kept
as the server wrote it in data/environment/cowpea/raw/. This script reads them, checks them
against the cells asked for, and writes

    data/environment/cowpea/climate-2014-2023.csv   one row per cell
    data/environment/cowpea/climate-provenance.json sources, period, retrieval dates, counts

Run from the repository root:  python script/cowpea-envelope/02-read-climate.py
"""

import io
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ENV, RECENT, WATER_DTR, read_points

raw = sorted((ENV / "raw").glob("answer-*.txt"))
tables, headers = [], []
for f in raw:
    text = f.read_text()
    head, _, body = text.partition("\n\nid,")
    headers.append(head)
    tables.append(pd.read_csv(io.StringIO("id," + body), dtype={"id": str}))
clim = pd.concat(tables, ignore_index=True)

# every answer must cover the same period and name the same sources
period = {h.split("dates: ")[1].split("\n")[0] for h in headers}
assert period == {f"{RECENT[0]} to {RECENT[1]}"}, period
retrieved = sorted({h.split("retrieved: ")[1].split("\n")[0] for h in headers})
sources = sorted({line for h in headers for line in h.split("\n") if line.startswith("source: ")})

cells = read_points()
dup = clim.id[clim.id.duplicated()].tolist()
assert not dup, f"cells answered twice: {dup[:5]}"
missing = sorted(set(cells.id) - set(clim.id))
extra = sorted(set(clim.id) - set(cells.id))
assert not missing and not extra, (missing[:5], extra[:5])

n_days = int(clim.days.max())
clim = clim.rename(
    columns={"precip_mm_sum": "rain_total_mm", "tmax_c_mean": "tmax_c", "tmin_c_mean": "tmin_c"}
)
years = n_days / 365.25
clim["rain_mm_year"] = clim.rain_total_mm / years
clim["tmean_c"] = (clim.tmax_c + clim.tmin_c) / 2
clim["dtr_c"] = clim.tmax_c - clim.tmin_c

# completeness. A cell is usable only when every day of the period holds a value for the three variables.
complete = (clim.precip_mm_days == n_days) & (clim.tmax_c_days == n_days) & (clim.tmin_c_days == n_days)
clim["complete"] = complete
clim["no_data"] = (clim.precip_mm_days == 0) | (clim.tmax_c_days == 0)
clim["water_like"] = complete & (clim.dtr_c < WATER_DTR)
clim.loc[~complete, ["rain_mm_year", "tmax_c", "tmin_c", "tmean_c", "dtr_c"]] = float("nan")

out = cells.merge(
    clim[["id", "rain_mm_year", "tmax_c", "tmin_c", "tmean_c", "dtr_c", "precip_mm_days", "tmax_c_days", "tmin_c_days",
          "complete", "no_data", "water_like"]],
    on="id",
)
out["usable"] = out.complete & ~out.water_like
out.to_csv(ENV / "climate-2014-2023.csv", index=False, float_format="%.4f")

prov = {
    "tool": "environment-data server, daily_weather, summary total",
    "server": "https://environment-data-mcp-120094384910.us-west1.run.app/mcp",
    "sources": sources,
    "period": f"{RECENT[0]} to {RECENT[1]}",
    "days_in_period": n_days,
    "retrieved": retrieved,
    "answers": len(raw),
    "cells_asked": len(cells),
    "cells_complete": int(complete.sum()),
    "cells_without_any_value": int(clim.no_data.sum()),
    "cells_partly_missing": int((~complete & ~clim.no_data).sum()),
    "cells_water_like": int(clim.water_like.sum()),
    "cells_usable": int(out.usable.sum()),
    "note": "Values are gridded estimates for the 0.05 degree cell, not station readings. "
    "rain_mm_year is the period total divided by the period length in years. "
    "tmax_c and tmin_c are means of the daily values.",
}
(ENV / "climate-provenance.json").write_text(json.dumps(prov, indent=2))
print(json.dumps(prov, indent=2))
print(out[out.usable][["rain_mm_year", "tmax_c", "tmin_c", "dtr_c"]].describe().round(2).to_string())
print("cells without usable values, by what they hold")
print(out[~out.usable].groupby(["no_data", "water_like"])[["n_landrace", "n_wild", "n_production"]].agg(lambda s: int((s > 0).sum())).to_string())
