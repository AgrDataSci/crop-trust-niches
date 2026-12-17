"""Step 6. Build the website in docs/ from the result tables.

    docs/index.html      overview across crops
    docs/<crop>.html     one page per crop

Every number on the pages is read from output/crop-envelopes/, so the pages follow the results when they change.
Shared style and script are docs/site.css and docs/site.js.

Run from the repository root:  python script/crop-envelopes/06-build-site.py
"""

import html
import json
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ARID_MM, CROPS, DATA, DOCS, ENV, OUT, SEASON_MONTHS, SHARED_COORD

NOTES = {
    "common-bean": "MapSPAM groups all dry beans under one class. In India that class holds pulses other than <i>Phaseolus vulgaris</i>, so the gaps there say more about the production layer than about the common bean collection.",
    "rice": "The wild relative file of the 2024 study is shared between rice and African rice. Cultivated <i>Oryza glaberrima</i> was left out of the wild set.",
    "african-rice": "The wild relative file of the 2024 study is shared between rice and African rice, so the wild set includes Asian species of the primary genepool. Cultivated <i>Oryza glaberrima</i> was left out of it.",
    "potato": "Landrace sites of potato are mostly Andean. Much of today's potato area, in the lowlands of China and India, in Europe and in North America, has climates the Andes do not offer, and is planted with modern varieties.",
}
BLOG = "https://agro.biodiver.se/2026/12/probing-the-climatic-envelope-of-cowpea/"
FONTS = ('<link rel="preconnect" href="https://fonts.googleapis.com">\n<link href="https://fonts.googleapis.com/css2?family=Public+Sans:wght@400;500;600'
         '&family=Spectral:wght@500;600&display=swap" rel="stylesheet">\n<link rel="stylesheet" href="site.css">')
prov = json.loads((ENV / "climate-provenance.json").read_text())
checks = json.loads((OUT / "checks.json").read_text())
summary = pd.read_csv(OUT / "summary.csv")
RETRIEVED = sorted(set(prov["retrieved"].values()))[-1]
e = html.escape


def n(x):
    return f"{int(x):,}"


def listing(d, k=3, unit=""):
    """'Niger 14, Mali 3' from a dict of counts."""
    return ", ".join(f"{e(str(a))} {n(b)}{unit[:-1] if unit.endswith('cells') and b == 1 else unit}" for a, b in list(d.items())[:k])


def names(d, k=3):
    items = [e(str(a)) for a in list(d)[:k]]
    return items[0] if len(items) == 1 else ", ".join(items[:-1]) + " and " + items[-1]


def nav(here):
    links = [f'<a class="home{" here" if here == "index" else ""}" href="index.html">All crops</a>']
    links += [f'<a{" class=here" if here == s else ""} href="{s}.html">{e(c["name"])}</a>' for s, c in CROPS.iterrows()]
    return '<nav class="crops" aria-label="Crops">' + "".join(links) + "</nav>"


def page(title, search, body, script=""):
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{e(title)}</title>
<meta name="claude:search" content="{e(search)}">
{FONTS}
</head>
<body>
<main>
{body}
</main>
{script}
</body>
</html>
"""


def figure(src, alt, caption):
    return f'<figure><img src="{src}" alt="{e(alt)}" loading="lazy"><figcaption>{caption}</figcaption></figure>'


def verdict(share):
    return "Almost entirely." if share < 2 else "Largely." if share < 10 else "For most of them." if share < 25 else "Only in part."


def crop_page(slug):
    c = CROPS.loc[slug]
    R = json.loads((OUT / slug / "results.json").read_text())
    name, low, cnt = c["name"], (c["name"] if c["name"].startswith("African") else c["name"].lower()), R["counts"]
    g, w, cb = R.get("gaps"), R.get("wild"), R.get("collection_beyond_production")
    sl = pd.read_csv(OUT / slug / "shortlist-50.csv")
    S = []
    level = R["crop"]["wild_level"]

    # header and tiles
    if g:
        matched = g["production_cells"] - g["gap_cells"]
        lede = (f"{verdict(g['gap_share_pct'])} Of {n(g['production_cells'])} production cells, {n(matched)} have a close climate match among the "
                f"collection sites of landrace accessions.")
        if g["gap_cells"]:
            lede += f" The {n(g['gap_cells'])} that do not are mainly in {names(g['gap_countries'])}."
        h1 = f"Does the {low} collection cover the climates where {low} is grown?"
    else:
        lede = (f"MapSPAM has no layer for {low}, so this page describes the climate envelope of the collection and a shortlist, "
                f"without a comparison with production areas.")
        h1 = f"Which climates does the {low} collection hold?"
    S.append(f"""<header><section>
  <div class="kicker">{e(name)} · <i>{e(c.species)}</i></div>
  <h1>{h1}</h1>
  <p class="lede">{lede}</p>
  <p class="byline">Climate is the 2014 to 2023 mean of CHIRPS v3 rainfall and CHIRTS-ERA5 temperature on a grid of about 5 km, read on {RETRIEVED}. Methods, checks and limits are on the <a href="index.html">overview page</a>.</p>
</section></header>""")
    tiles = []
    if g:
        tiles.append(f'<div class="tile"><b>{100 - g["gap_share_pct"]:.1f}%</b><span>of production cells have a close climate match in the collection</span></div>')
        tiles.append(f'<div class="tile alert"><b>{n(g["gap_cells"])}</b><span>gap cells' + (f', most of them in {e(next(iter(g["gap_countries"])))}' if g["gap_cells"] else "") + "</span></div>")
        tiles.append(f'<div class="tile"><b>{g["local"]["share_matching_within_100km_pct"]:.0f}%</b><span>of production cells have a matching accession collected within 100 km</span></div>')
        tiles.append(f'<div class="tile"><b>{cb["share_pct"]:.0f}%</b><span>of collection cells hold climates outside the production sample</span></div>')
    else:
        tiles.append(f'<div class="tile"><b>{n(cnt["landrace accessions in usable cells"])}</b><span>landrace accessions with usable coordinates and climate</span></div>')
        tiles.append(f'<div class="tile"><b>{n(cnt["landrace cells usable"])}</b><span>grid cells with landraces</span></div>')
        if w:
            tiles.append(f'<div class="tile"><b>{w["share_beyond_pct"]:.0f}%</b><span>of wild relative cells hold climates beyond the landrace envelope</span></div>')
    tiles.append(f'<div class="tile"><b>{n(R["shortlist"]["n"])}</b><span>accessions shortlisted to span the envelope' + (" and face the gaps" if "faces a gap" in R["shortlist"]["roles"] else "") + "</span></div>")
    S.append('<section aria-label="Summary"><div class="tiles">' + "".join(tiles) + "</div></section>")
    if slug in NOTES:
        S.append(f"<section><p><b>Read with care.</b> {NOTES[slug]}</p></section>")

    # what was compared
    items = [f"{n(cnt['landrace accessions in usable cells'])} landrace accessions in {n(cnt['landrace cells usable'])} grid cells ({listing(R['landrace_countries'], 4, ' cells')}). "
             f"{n(cnt['landrace records on those coordinates, dropped'])} records on {n(cnt[f'landrace coordinates with {SHARED_COORD} or more accessions'])} coordinates shared by {SHARED_COORD} or more accessions were dropped as place centroids."]
    if cnt["wild cells usable"]:
        taxa = ", ".join(f"<i>{e(t)}</i>" for t in list(R["wild_taxa"])[:3])
        items.append(f"{n(cnt['wild accessions in usable cells'])} wild relative records of the {level} genepool in {n(cnt['wild cells usable'])} cells, mostly {taxa}.")
    if g:
        items.append(f"{n(g['production_cells'])} production cells from MapSPAM 2010 pixels with 500 ha or more of {low}, all production systems ({listing(R['production_countries'], 4)}).")
    alt1 = f"World map in the Equal Earth projection with landrace collection cells of {low} as teal circles, wild relative cells as purple triangles" + (" and production pixels as orange squares." if g else ".")
    S.append(f"""<section>
  <h2>What was compared</h2>
  <ul>{"".join(f"<li>{i}</li>" for i in items)}</ul>
  {figure(f"figures/{slug}/fig1-map.png", alt1, "Figure 1. The cells of the analysis. Landrace sites are teal circles, wild relatives purple triangles, production pixels orange squares. Equal Earth projection.")}
</section>""")

    # envelope
    lr_env = R["envelope"]["landrace"]
    text = (f"Landrace sites span {lr_env['rain_mm_year']['p05']:,.0f} to {lr_env['rain_mm_year']['p95']:,.0f} mm of rain per year, mean daily maxima of "
            f"{lr_env['tmax_c']['p05']:.1f} to {lr_env['tmax_c']['p95']:.1f} °C and mean daily minima of {lr_env['tmin_c']['p05']:.1f} to {lr_env['tmin_c']['p95']:.1f} °C "
            f"(5th to 95th percentile of cells). The wettest {SEASON_MONTHS} months bring {lr_env['season_rain_share_pct']['median']:.0f}% of the yearly rain at the median site.")
    if g:
        pe = R["envelope"]["production"]
        text += (f" Production cells span {pe['rain_mm_year']['p05']:,.0f} to {pe['rain_mm_year']['p95']:,.0f} mm, {pe['tmax_c']['p05']:.1f} to {pe['tmax_c']['p95']:.1f} °C "
                 f"and {pe['tmin_c']['p05']:.1f} to {pe['tmin_c']['p95']:.1f} °C. {n(g['outside_range_cells'])} production cells lie outside the range of the collection in at least one variable.")
        text2 = (f"<p>The collection is wider than the production sample in several directions. {n(cb['colder_nights_than_any_production_cell'])} collection cells have colder nights than any production cell, "
                 f"{n(cb['hotter_days_than_any_production_cell'])} have hotter days, {n(cb['wetter_than_any_production_cell'])} are wetter and {n(cb['drier_than_any_production_cell'])} are drier.</p>")
    else:
        text2 = ""
    alt2 = f"Two scatter plots of yearly rainfall on a log axis against mean daily maximum and minimum temperature for {low} landrace, wild relative" + (" and production cells, with production gaps as black diamonds." if g else " cells.")
    S.append(f"""<section>
  <h2>The climate envelope</h2>
  <p>{text}</p>{text2}
  {figure(f"figures/{slug}/fig2-envelope.png", alt2, "Figure 2. Climate envelope of landrace sites (teal circles), wild relatives (purple triangles) and production pixels (orange squares). Black diamonds mark production gaps.")}
</section>""")

    # gaps
    if g:
        p = (f"{n(g['gap_cells'])} production cells ({g['gap_share_pct']}%, 95% interval {g['gap_share_ci95_pct'][0]} to {g['gap_share_ci95_pct'][1]}) are farther from every landrace site than "
             f"{R['threshold']:.3f} standard deviations, the spacing that 95% of landrace sites keep to their nearest neighbour.")
        if g["gap_cells"]:
            gc = g["gap_climate"]
            drv = ", ".join(f"{e(k)} in {n(v)} cells" for k, v in list(g["drivers"].items())[:3])
            p += (f" Gap cells have a median of {gc['rain_mm_year'][1]:,.0f} mm of rain per year (from {gc['rain_mm_year'][0]:,.0f} to {gc['rain_mm_year'][2]:,.0f}) and mean daily maxima of "
                  f"{gc['tmax_c'][0]:.1f} to {gc['tmax_c'][2]:.1f} °C. Against their nearest collection site, the main difference is {drv}.")
        p2 = (f"The count depends on the threshold. A stricter rule (90th percentile) gives {g['sensitivity']['p90']}% and a looser one (99th percentile) gives {g['sensitivity']['p99']}%. "
              f"With rainy-season climate (the wettest {SEASON_MONTHS} months) in place of yearly climate the share is {g['season']['gap_share_pct']}%.")
        rows = "".join(
            f"<tr><td>{e(k)}</td><td class=num>{n(v[0])}</td><td class=num>{n(v[1])}</td><td><span class=bar style=\"width:{max(2, 80 * v[0] / v[1]):.0f}px\"></span>{100 * v[0] / v[1]:.0f}%</td></tr>"
            for k, v in g["gap_country_shares"].items())
        table = (f'<div class="tablewrap"><table><thead><tr><th>Country</th><th class=num>Gap cells</th><th class=num>Production cells</th><th>Share that are gaps</th></tr></thead><tbody>{rows}</tbody></table></div>'
                 if rows else "")
        alt3 = f"Map of {low} production pixels coloured from pale yellow to dark blue by climate distance to the nearest landrace site. Black diamonds mark the {n(g['gap_cells'])} gaps. Grey dots are landrace sites."
        S.append(f"""<section>
  <h2>Where the gaps are</h2>
  <p>{p}</p>
  <p>{p2}</p>
  {figure(f"figures/{slug}/fig3-gaps.png", alt3, "Figure 3. Production pixels coloured by climate distance to the nearest landrace collection site. Diamonds mark gaps. Grey dots are landrace collection sites. Equal Earth projection.")}
  {table}
</section>""")
        loc = g["local"]
        p = (f"For {loc['share_matching_within_100km_pct']:.0f}% of production cells an accession with a matching climate was collected within 100 km, and for "
             f"{loc['share_matching_within_500km_pct']:.0f}% within 500 km.")
        if loc["median_km_to_matching_accession"] is not None:
            p += f" The median distance is {loc['median_km_to_matching_accession']:,.0f} km."
        if loc["far_match_countries"]:
            p += f" For {loc['share_matching_only_beyond_500km_pct']:.0f}% the only matches come from more than 500 km away ({listing(loc['far_match_countries'], 3, ' cells')})."
        S.append(f"<section>\n  <h2>How local the matching accessions are</h2>\n  <p>{p}</p>\n</section>")

    # wild relatives
    if w:
        p = (f"{n(w['cells_beyond_landrace_envelope'])} of {n(w['cells'])} wild relative cells ({w['share_beyond_pct']}%) hold climates that no landrace site covers within the threshold"
             + (f" ({listing(w['beyond_countries'], 3, ' cells')})." if w["cells_beyond_landrace_envelope"] else "."))
        if g and g["gap_cells"]:
            p += f" Adding the wild relatives to the collection closes {n(g['gaps_closed_by_wild']) if g['gaps_closed_by_wild'] else 'none'} of the {n(g['gap_cells'])} production gaps."
        p += " Wild sites far outside the known range of a taxon deserve a coordinate check before use."
        S.append(f"<section>\n  <h2>What the wild relatives add</h2>\n  <p>{p}</p>\n</section>")

    # shortlist
    roles = R["shortlist"]["roles"]
    p = []
    if roles.get("faces a gap"):
        p.append(f"{n(roles['faces a gap'])} accessions come from the collection sites nearest in climate to the production gaps.")
    p.append("One sits at the centre of the envelope. The others were added one at a time, each the site farthest in climate from those already chosen, so the set spans the envelope with as little overlap as possible.")
    p.append(f"The set covers {n(R['shortlist']['countries'])} countries. Sites under {ARID_MM} mm of rain per year were not eligible, and neither were {n(R['isolated']['accessions'])} lone accessions whose climate is far from every other one. Those are listed for a coordinate check.")
    sl["role"] = sl.role.str.replace(r" \(.*", "", regex=True)
    rows = sl[["order", "database_id", "source_db", "country", "region", "role", "lat", "lon", "rain_mm_year", "tmax_c", "tmin_c"]].round(
        {"lat": 2, "lon": 2, "rain_mm_year": 0, "tmax_c": 1, "tmin_c": 1}).fillna("").values.tolist()
    heads = ["Pick", "Identifier", "Source", "Country", "Region", "Role", "Lat", "Lon", "Rain mm/yr", "Tmax °C", "Tmin °C"]
    alt4 = f"Scatter of yearly rainfall against mean temperature for {low}. Grey dots are landrace sites" + (", orange squares production pixels" if g else "") + f". Larger markers show the {len(sl)} shortlisted accessions by role."
    S.append(f"""<section>
  <h2>{n(len(sl))} accessions to test</h2>
  <p>{" ".join(p)}</p>
  <p>The identifiers come from the source compilation and are not accession numbers. A lookup in Genesys comes before any request for seed.</p>
  {figure(f"figures/{slug}/fig4-shortlist.png", alt4, "Figure 4. The shortlist in climate space. Diamonds face the gaps, triangles sit on the edge of the envelope, circles inside it and the star at its centre.")}
  <div class="controls">
    <label for="f-region">Region</label><select id="f-region"><option value="">All regions</option></select>
    <label for="f-role">Role</label><select id="f-role"><option value="">All roles</option></select>
    <span id="count"></span>
  </div>
  <div class="tablewrap"><table id="shortlist"><thead><tr>{"".join(f'<th><button data-k="{i}">{h}</button></th>' for i, h in enumerate(heads))}</tr></thead><tbody></tbody></table></div>
</section>""")
    S.append(f"""<section>
  <h2>Data</h2>
  <p>The tables behind this page are in <a href="https://github.com/AgrDataSci/crop-trust-niches/tree/main/output/crop-envelopes/{slug}"><code>output/crop-envelopes/{slug}</code></a>. Of the {n(cnt['cells of the crop'])} cells of this crop, {n(cnt['cells usable'])} are usable, {n(cnt['cells dropped as water-like'])} were set aside as water or coast and {n(cnt['cells without all climate values'])} lack values.</p>
</section>""")
    script = f"<script>const ROWS = {json.dumps(rows, ensure_ascii=False)};</script>\n<script src=\"site.js\"></script>"
    search = (f"Results page on the climate envelope of {low} genebank accessions" + (" and the gaps against production areas" if g else "") +
              ". It shows summary figures, maps and charts and a filterable list of shortlisted accessions. Part of a set of collection gap analyses for eleven crops.")
    (DOCS / f"{slug}.html").write_text(page(f"{name} climate envelope", search, nav(slug) + "\n" + "\n".join(S), script), encoding="utf-8")


def index_page():
    s = summary.copy()
    tot_acc, tot_cells = int(s.landrace_accessions.sum()), prov["cells_usable"]
    sp = s.dropna(subset=["gap_share_pct"]).sort_values("gap_share_pct")
    best, worst = sp.iloc[0], sp.iloc[-1]
    low = sp[sp.gap_share_pct < 5]
    rows = ""
    for r in s.sort_values("gap_share_pct", na_position="last").itertuples():
        if pd.notna(r.gap_share_pct):
            gap = f'<td class=num>{n(r.gap_cells)} of {n(r.production_cells)}</td><td><span class=bar style="width:{max(2, 1.6 * r.gap_share_pct):.0f}px"></span>{r.gap_share_pct:.1f}%</td><td class=num>{r.gap_share_season_pct:.1f}%</td><td>{e(str(r.main_gap_country)) if r.gap_cells else ""}</td><td class=num>{r.match_within_100km_pct:.0f}%</td>'
        else:
            gap = "<td colspan=5>no production layer in MapSPAM</td>"
        wild = f"{r.wild_cells_beyond_landraces_pct:.0f}%" if pd.notna(r.wild_cells_beyond_landraces_pct) else ""
        rows += f'<tr><td><a href="{r.slug}.html">{e(r.crop)}</a></td><td class=num>{n(r.landrace_accessions)}</td><td class=num>{n(r.landrace_cells)}</td>{gap}<td class=num>{wild}</td></tr>'
    by = sp[sp.gap_cells > 0].groupby("main_gap_country", sort=False).crop.apply(lambda x: names({v.lower(): 0 for v in x}, 9))
    where = ("The share is low where production still sits close to the places where landraces were collected, and high where much of today's "
             "production lies far from them. Most gaps are in " + ", ".join(f"{e(k)} for {v}" for k, v in by.items()) + ".")
    cd = checks["server_against_direct_read"]
    pilot = json.loads((ROOT_OUT_PILOT / "results.json").read_text()) if (ROOT_OUT_PILOT / "results.json").exists() else None
    note = ""
    if pilot:
        hi = pilot["high_input_set"]
        note = f"""<section>
  <h2>A note on the 2024 production sample</h2>
  <p>The production sample stored with the 2024 study (<code>data/spam-production-areas-sampled-points.csv</code>) fits the rainfed high-input layer of MapSPAM, not all production systems. For cowpea it holds almost no pixel in Nigeria ({listing(hi['countries'])} of the {n(hi['cells'])} cells drawn). This analysis uses the all-systems pixels in <code>data/spam-crop-presence.csv</code> for every crop. The envelopes of production areas in the 2024 study would benefit from a rerun with the all-systems layer.</p>
</section>"""
    body = f"""{nav("index")}
<header><section>
  <div class="kicker">Collection gap analysis, December 2026</div>
  <h1>Do genebank collections cover the climates where crops are grown?</h1>
  <p class="lede">For {len(low)} of {len(sp)} crops fewer than 5% of production cells lack a close climate match among landrace collection sites. The share runs from {best.gap_share_pct:.1f}% for {e(best.crop.lower())} to {worst.gap_share_pct:.1f}% for {e(worst.crop.lower())}.</p>
  <p class="byline">Prepared by Kauê de Sousa and Marie-Angélique Laporte with Claude, on the data of the 2024 study for the Global Crop Diversity Trust by Julian Ramirez-Villegas, Kauê de Sousa and Hannes Gaisberger. The approach follows the blog post by Guarino (2026), <a href="{BLOG}">Probing the climatic envelope of cowpea</a>, and extends it to production areas, wild relatives and {len(s)} crops. Climate values read on {RETRIEVED}.</p>
</section></header>
<section aria-label="Summary"><div class="tiles">
  <div class="tile"><b>{len(s)}</b><span>crops, {len(sp)} of them with production areas in MapSPAM</span></div>
  <div class="tile"><b>{n(tot_acc)}</b><span>landrace accessions with usable coordinates and climate</span></div>
  <div class="tile"><b>{n(tot_cells)}</b><span>grid cells of about 5 km with ten years of daily rainfall and temperature</span></div>
  <div class="tile alert"><b>{worst.gap_share_pct:.0f}%</b><span>of {e(worst.crop.lower())} production cells are climate gaps, the highest share</span></div>
</div></section>
<section>
  <h2>The crops side by side</h2>
  <p>A production cell is a gap when no landrace collection site has nearly the same yearly rainfall, day temperature and night temperature. Each crop has its own page with maps, the gap countries and a shortlist of 50 accessions.</p>
  <div class="tablewrap"><table><thead><tr><th>Crop</th><th class=num>Landrace accessions</th><th class=num>Landrace cells</th><th class=num>Gap cells</th><th>Gap share</th><th class=num>Rainy season</th><th>Most gaps in</th><th class=num>Match within 100 km</th><th class=num>Wild cells beyond landraces</th></tr></thead><tbody>{rows}</tbody></table></div>
  {figure("figures/overview-gaps.png", "Dot plot of the share of production cells that are climate gaps for each crop, ordered from the lowest to the highest, with 95 percent bootstrap intervals for yearly climate and open diamonds for rainy-season climate.", "Figure 1. Share of production cells without a close climate match among landrace sites. Dots use yearly climate, with 95% bootstrap intervals. Open diamonds use the climate of the wettest four months.")}
  <p>{where}</p>
  <p>The shares are comparable in method, not in meaning. The threshold is the spacing inside each collection, so a dense collection sets a stricter bar than a sparse one. A low share says the production climates are well sampled. It says nothing about traits, and climate similarity is a screen that trials must confirm.</p>
</section>
<section>
  <h2>How it was done</h2>
  <ol>
    <li>Landrace records come from the compilation of Ramirez-Villegas et al. (2022) and wild relative records from Castañeda-Álvarez et al. (2016), as stored in the repository of the 2024 study. Coordinates shared by {SHARED_COORD} or more landrace accessions were dropped as place centroids, the rule used by Guarino (2026).</li>
    <li>Wild relatives are the closest genepool level the file holds for the crop, the primary genepool for nine crops and the secondary for pigeonpea and sweet potato. Cultivated <i>Oryza glaberrima</i> was left out of the wild sets of both rice crops.</li>
    <li>Production cells are the 2,000 MapSPAM 2010 pixels per crop with 500 ha or more, all production systems. MapSPAM has no layer for African rice.</li>
    <li>Every record was assigned to a cell of 0.05°. Each cell takes its 2014 to 2023 mean of daily CHIRPS v3 rainfall and CHIRTS-ERA5 maximum and minimum temperature, the window and sources of Guarino (2026). The data were read with the environment data layer of <a href="https://github.com/AgrDataSci/maniva">maniva</a>.</li>
    <li>Rainfall (log scale), day temperature and night temperature were standardised with the landrace cells of each crop. A production cell is a gap when its nearest landrace cell is farther than the 95th percentile of nearest-neighbour distances among the landrace cells.</li>
    <li>The rainy season is the wettest window of {SEASON_MONTHS} consecutive months in the monthly means of each cell. The gap analysis was repeated with rainfall and temperature of that window.</li>
    <li>The shortlist takes the collection sites nearest to the gaps, then the centre of the envelope, then adds the site farthest in climate from those already chosen until 50 are reached.</li>
  </ol>
</section>
<section>
  <h2>How far to trust it</h2>
  <ul>
    <li>{n(prov['cells_asked'])} cells were read from the stores. {n(prov['cells_usable'])} are usable. {n(prov['cells_water_like'])} were set aside as water or coast (day-night range under 5 °C) and {n(prov['cells_without_all_values'])} lack values, most of them north of 60°N, where CHIRPS ends.</li>
    <li>Two routes gave one answer. {n(cd['cells_with_values_in_both'])} cowpea cells were fetched earlier through the environment-data server of maniva and again here straight from the stores. The largest difference is {cd['max_rel_difference_rain_pct']}% of yearly rainfall and {max(cd['max_abs_difference_c'].values())} °C.</li>
    <li>Counts on every page are read from the result tables, and the tables were checked against each other.</li>
  </ul>
  <h3>Limits</h3>
  <ul>
    <li>The rainy season is a rainfall window, not a crop calendar. It misses irrigated crops and crops grown on stored moisture or in the cool season, such as chickpea and much of the wheat and potato area. Crop calendars are the next step.</li>
    <li>CHIRTS-ERA5 is an experimental product and may run warm at some highland sites. CHIRPS ends at 60° of latitude.</li>
    <li>The window 2014 to 2023 is the recent climate. It is not the climate at collection and not a projection.</li>
    <li>MapSPAM describes the year 2010 and 2,000 pixels per crop. Small production areas can be missing from the sample.</li>
    <li>Coordinates in the source compilations carry errors. Isolated accessions are listed per crop for a check and were kept out of the shortlists.</li>
    <li>Shortlist identifiers come from the source compilation and are not accession numbers.</li>
  </ul>
</section>
{note}
<section>
  <h2>Data and code</h2>
  <p>Everything is in <a href="https://github.com/AgrDataSci/crop-trust-niches">AgrDataSci/crop-trust-niches</a>. The result tables are in <code>output/crop-envelopes</code>, the scripts in <code>script/crop-envelopes</code> and the climate of every cell in <code>data/environment/all-crops</code>. The pages are rebuilt from the result tables by <code>06-build-site.py</code>.</p>
  <p>Generated with AI through <a href="https://doi.org/10.5281/zenodo.24011051">maniva</a>, an open commons for agricultural research, and its <a href="https://doi.org/10.5281/zenodo.25092615">environment data layer</a>. Rainfall from CHIRPS v3 (Funk et al. 2026, <a href="https://doi.org/10.15780/G2JQ0P">doi 10.15780/G2JQ0P</a>). Temperature from <a href="https://huggingface.co/datasets/CGIAR-CDH/chirts-era5-daily">CHIRTS-ERA5</a>. Guarino L (2026), <a href="{BLOG}">Probing the climatic envelope of cowpea</a>, Agricultural Biodiversity Weblog. Landraces from Ramirez-Villegas et al. (2022, <a href="https://doi.org/10.1038/s41477-022-01144-8">Nature Plants</a>). Wild relatives from Castañeda-Álvarez et al. (2016, Nature Plants). Production areas from MapSPAM 2010 v2.0 (<a href="https://doi.org/10.7910/DVN/PRFF8V">IFPRI 2019</a>).</p>
</section>"""
    search = ("Overview page of climate envelope and collection gap analyses for eleven crops held in genebanks. It shows a table comparing the crops, "
              "a chart of gap shares, methods, checks and limits, with links to one page per crop. A plain scientific results site with a green accent.")
    (DOCS / "index.html").write_text(page("Crop collection climate envelopes", search, body), encoding="utf-8")


ROOT_OUT_PILOT = OUT.parent / "cowpea-envelope"

if __name__ == "__main__":
    for slug in CROPS.index:
        crop_page(slug)
    index_page()
    (DOCS / ".nojekyll").write_text("")
    print("wrote docs/index.html and", len(CROPS), "crop pages")
