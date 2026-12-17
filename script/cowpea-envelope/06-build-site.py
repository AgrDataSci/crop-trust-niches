"""Step 6. Build the website docs/index.html from the result tables.

Every number on the page is read from output/cowpea-envelope/, so the page follows the results when they change.
The page template is docs/template.html. Tokens such as [[gap_cells]] are replaced with values.

Run from the repository root:  python script/cowpea-envelope/06-build-site.py
"""

import html
import json
import re
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import DOCS, ENV, OUT

R = json.loads((OUT / "results.json").read_text())
C = json.loads((OUT / "checks.json").read_text())
P = json.loads((ENV / "climate-provenance.json").read_text())
gaps = pd.read_csv(OUT / "production-gaps.csv")
sl = pd.read_csv(OUT / "shortlist-50.csv")
g, cnt, loc, wild, cb, ax = R["gaps"], R["counts"], R["gaps"]["local"], R["wild"], R["collection_beyond_production"], R["africa_extremes"]
gp = gaps[gaps.gap]


def n(x):
    return f"{int(x):,}"


def top(d, k=3):
    return ", ".join(f"{name} {n(v)}" for name, v in list(d.items())[:k])


T = {
    "retrieved": P["retrieved"][0],
    "cells_total": n(cnt["cells in total"]),
    "cells_usable": n(cnt["cells usable"]),
    "cells_water": n(cnt["cells dropped as water-like"]),
    "cells_nodata": n(cnt["cells without climate values"]),
    "lr_records": n(cnt["landrace records in file"]),
    "lr_shared_coords": n(cnt["landrace coordinates with 10 or more accessions"]),
    "lr_dropped": n(cnt["landrace records on those coordinates, dropped"]),
    "lr_cells": n(cnt["landrace cells usable"]),
    "lr_acc": n(cnt["landrace accessions in usable cells"]),
    "wild_records": n(cnt["wild Vigna unguiculata records with coordinates, kept"]),
    "wild_cells": n(cnt["wild cells usable"]),
    "not_cowpea": n(cnt["of which Vigna radiata (mung bean) or V. vexillata, not cowpea genepool"]),
    "prod_cells": n(g["production_cells"]),
    "prod_countries": top(R["production_countries"]),
    "gap_cells": n(g["gap_cells"]),
    "matched_cells": n(g["production_cells"] - g["gap_cells"]),
    "matched_pct": f"{100 - g['gap_share_pct']:.1f}",
    "gap_pct": f"{g['gap_share_pct']:.1f}",
    "gap_ci": f"{g['gap_share_ci95_pct'][0]:.1f} to {g['gap_share_ci95_pct'][1]:.1f}",
    "gap_country": ", ".join(g["gap_countries"]),
    "gap_lat": f"{gp.lat.min():.1f} and {gp.lat.max():.1f}°N",
    "gap_lon": f"{gp.lon.min():.1f} and {gp.lon.max():.1f}°E",
    "gap_rain": f"{gp.rain_mm_year.min():.0f} to {gp.rain_mm_year.max():.0f}",
    "gap_tmax": f"{gp.tmax_c.min():.1f} to {gp.tmax_c.max():.1f}",
    "threshold": f"{g['threshold']:.3f}",
    "half_pct": f"{g['share_within_half_threshold_pct']:.0f}",
    "sens90": f"{g['sensitivity']['p90']['gap_share_pct']:.1f}",
    "sens99": f"{g['sensitivity']['p99']['gap_share_pct']:.1f}",
    "outside_range": n(g["outside_range_cells"]),
    "within100": f"{loc['share_matching_within_100km_pct']:.0f}",
    "within500": f"{loc['share_matching_within_500km_pct']:.0f}",
    "beyond500": f"{loc['share_matching_only_beyond_500km_pct']:.0f}",
    "median_match_km": f"{loc['median_km_to_matching_accession']:.0f}",
    "far_countries": top(loc["far_match_countries"], 2),
    "gaps_closed_wild": n(g["gaps_closed_by_wild"]),
    "wild_beyond": n(wild["cells_beyond_landrace_envelope"]),
    "wild_beyond_ssa": n(wild["cells_beyond_in_sub_saharan_africa"]),
    "wild_beyond_out": n(wild["cells_beyond_outside_native_range"]),
    "wild_beyond_countries": top({k: v for k, v in wild["beyond_countries"].items() if k in ("Botswana", "Zimbabwe", "South Africa")}),
    "cb_pct": f"{cb['share_pct']:.0f}",
    "cb_cold": n(cb["colder_nights_than_any_production_cell"]),
    "cb_wet": n(cb["wetter_than_any_production_cell"]),
    "cb_hot": n(cb["hotter_days_than_any_production_cell"]),
    "hi_cells": n(R["high_input_set"]["cells"]),
    "hi_gap_pct": f"{R['high_input_set']['gap_share_pct']:.1f}",
    "hi_countries": top(R["high_input_set"]["countries"]),
    "x_hotdry": f"{ax['corners']['hot and dry']['accessions']} in {ax['corners']['hot and dry']['cells']} cells",
    "x_hotwet": f"{ax['corners']['hot and wet']['accessions']} in {ax['corners']['hot and wet']['cells']} cell",
    "x_colddry": f"{ax['corners']['cold and dry']['accessions']} in {ax['corners']['cold and dry']['cells']} cells",
    "x_coldwet": f"{ax['corners']['cold and wet']['accessions']} in {ax['corners']['cold and wet']['cells']} cells",
    "x_hottest": f"{ax['hottest_days']['tmax_c']:.1f} °C in {ax['hottest_days']['country']}",
    "x_coldest": f"{ax['coldest_nights']['tmin_c']:.1f} °C in {ax['coldest_nights']['country']}",
    "x_wettest": f"{ax['wettest']['rain_mm_year']:,.0f} mm in {ax['wettest']['country']}",
    "sl_n": n(R["shortlist"]["n"]),
    "sl_gap": n(R["shortlist"]["roles"].get("faces a gap", 0)),
    "sl_africa": n(R["shortlist"]["africa"]),
    "sl_countries": n(R["shortlist"]["countries"]),
    "isolated": n(R["isolated"]["accessions"]),
    "chk_cells": n(C["second_request"]["cells"]),
    "chk_nbr": n(C["neighbours"]["cells_compared"]),
    "chk_odd": n(C["neighbours"]["cells_unlike_neighbours"]),
    "answers": n(P["answers"]),
}

sl["role"] = sl.role.str.replace(r" \(.*", "", regex=True)
rows = sl[["order", "database_id", "source_db", "country", "region", "role", "lat", "lon", "rain_mm_year", "tmax_c", "tmin_c"]].round(
    {"lat": 2, "lon": 2, "rain_mm_year": 0, "tmax_c": 1, "tmin_c": 1}).values.tolist()
T["shortlist_json"] = json.dumps(rows, ensure_ascii=False)
gt = gp.sort_values("d_collection", ascending=False)[["lat", "lon", "rain_mm_year", "tmax_c", "tmin_c", "d_collection", "nearest_country", "nearest_km"]]
T["gap_rows"] = "\n".join(
    f"<tr><td>{r.lat:.2f}, {r.lon:.2f}</td><td>{r.rain_mm_year:.0f}</td><td>{r.tmax_c:.1f}</td><td>{r.tmin_c:.1f}</td>"
    f"<td>{r.d_collection:.2f}</td><td>{html.escape(str(r.nearest_country))}, {r.nearest_km:,.0f} km</td></tr>" for r in gt.itertuples())

page = (DOCS / "template.html").read_text(encoding="utf-8")
page = re.sub(r"\[\[([a-z0-9_]+)\]\]", lambda m: str(T.get(m.group(1), m.group(0))), page)
left = sorted(set(re.findall(r"\[\[([a-z0-9_]+)\]\]", page)))
assert not left, f"tokens without a value: {left}"
(DOCS / "index.html").write_text(page, encoding="utf-8")
(DOCS / ".nojekyll").write_text("")
print("wrote docs/index.html with", len(T), "values")
