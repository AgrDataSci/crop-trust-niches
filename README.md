# crop-trust-niches

Data and code behind the study *Assessing the crop diversity conserved in Article 15 collections for their importance to climate change adaptation* (Ramirez-Villegas, de Sousa and Gaisberger, 2024, final report to the Global Crop Diversity Trust), plus a 2026 analysis of the climate envelope of cowpea built on the same data.

The repository answers one practical question. Do the places where genebank accessions were collected cover the climates where the crop is grown?

## Start here

You do not need to code to use this work.

1. Open the website in `docs/index.html` (published with GitHub Pages once switched on). It shows the cowpea results, the maps and the list of 50 accessions.
2. Open `output/cowpea-envelope/shortlist-50.csv` in Excel if you only want the accession list.
3. Ask an AI assistant. Paste the link of this repository into Claude or ChatGPT and ask a question such as "Which cowpea production areas have no close climate match in the collection?". The assistant reads `AGENTS.md` and answers from the result tables.

Words such as cell, climate distance and gap are explained in the [glossary](#glossary) below.

## What the cowpea analysis found

The analysis follows the blog post by Guarino (2026), [Probing the climatic envelope of cowpea](https://agro.biodiver.se/2026/12/probing-the-climatic-envelope-of-cowpea/) and extends it. It uses the same climate window (2014 to 2023) and the same sources (CHIRPS v3 rainfall and CHIRTS-ERA5 temperature), fetched through the environment data layer of [maniva](https://github.com/AgrDataSci/maniva).

| Question | Answer |
|---|---|
| How much of the core production area has a close climate match in the collection? | 984 of 999 production cells (98.5%). No production cell lies outside the range of the collection. |
| Where are the gaps? | 15 cells (1.5%, 95% interval 0.8 to 2.3), all in eastern Niger between 14.1 and 14.9°N and 8.1 and 10.0°E, with 240 to 340 mm of rain per year. |
| Is the matching accession nearby? | For 83% of production cells a matching accession was collected within 100 km. For 7% the only matches come from more than 500 km away, most of them in Niger. |
| Do wild relatives help? | Wild cowpea closes 4 of the 15 gaps. 122 wild sites in southern Africa hold climates no landrace site covers, mainly drier places with cooler nights in Botswana, Zimbabwe and South Africa. |
| Does the collection hold climates beyond current production? | Yes. 79% of landrace cells lie outside the envelope of the production core. 564 cells have colder nights than any production cell and 255 are wetter. |
| Which accessions cover the envelope? | 50 accessions in `output/cowpea-envelope/shortlist-50.csv`. Five face the Niger gaps, the others span the envelope from its centre to its edges. |

The result agrees with the first recommendation of the 2024 report, which named the Sahel as the priority for new collecting, and it now carries numbers and coordinates.

### What is different from Guarino (2026)

| Guarino (2026) | This analysis |
|---|---|
| 15,326 IITA accessions from Genesys | 12,015 landrace records from five databases (Genesys, IITA, WIEWS, GBIF, USDA) and 1,513 wild cowpea records, already in this repository |
| Half-degree cells | The 0.05° cells of the climate grids, about 5 km |
| Africa only | All regions, with Africa reported apart |
| Extremes of the collection | Extremes, plus a gap analysis against 1,000 production pixels from MapSPAM |
| Oases and irrigated sites removed by judgement | One rule. Sites under 250 mm per year are left out of the shortlist |
| 50 accessions chosen with Claude | 50 accessions chosen by a stated algorithm that anyone can rerun |

One item on the list of next steps in Guarino (2026) remains open. Growing-season windows need daily weather, and the workspace where this analysis ran could not download daily tables (see [Limits](#limits)). The analysis therefore uses 10-year means, as the post did.

## Repository map

| Path | What it holds |
|---|---|
| `docs/` | The website, its figures, and the introduction of the 2024 report |
| `output/cowpea-envelope/` | Result tables and figures of the cowpea analysis. Start with `results.json` and `shortlist-50.csv` |
| `script/cowpea-envelope/` | Python scripts of the cowpea analysis, numbered in the order they run |
| `data/environment/cowpea/` | The cells, the climate values and every answer of the environment data server, kept as received |
| `data/landrace-processed/`, `data/cwr-processed/` | Georeferenced landrace and crop wild relative records for the ten crops of the 2024 study |
| `data/spam-*.csv` | Production pixels sampled from MapSPAM 2010 in 2024 |
| `script/*.R` | R scripts of the 2024 study, numbered in the order they run |
| `data/README.md`, `script/README.md` | Data dictionary and script guide |

## The 2024 study in brief

The study covered ten crops (rice, maize, wheat, potato, sweet potato, sorghum, common bean, chickpea, pigeon pea and cowpea). It compared the climate at the collection sites of accessions held under Article 15 of the Plant Treaty with the climate projected for 2050 and 2070 in the areas where each crop is grown. It used WorldClim 2.1 bioclimatic variables, five CMIP6 models and four emission scenarios, MapSPAM 2010 for crop areas and EcoCrop for suitability. The full introduction is in `docs/2024-study-introduction.md`.

The large inputs and outputs of that study are not in the repository (WorldClim layers, MapSPAM rasters, EcoCrop outputs). `script/README.md` lists where each one comes from and which script needs it.

## Reproduce the cowpea analysis

The scripts need Python 3.10 or newer with pandas, numpy, scipy, geopandas and matplotlib.

```sh
python script/cowpea-envelope/01-build-cells.py              # accessions and production pixels to grid cells
python script/cowpea-envelope/02-read-climate.py             # server answers to one climate table
python script/cowpea-envelope/03-envelope-gaps-shortlist.py  # envelope, gaps, wild relatives, shortlist
python script/cowpea-envelope/04-figures.py                  # figures
python script/cowpea-envelope/05-checks.py                   # checks, stops on an error
python script/cowpea-envelope/06-build-site.py               # website from the result tables
```

Steps 2 to 6 run offline from the files in the repository. Step 1 only needs a rerun when the crop or the cleaning rules change. New cells then need climate values from the environment data layer, as `script/README.md` explains. Settings such as the crop, the period and the thresholds sit in `script/cowpea-envelope/common.py`.

## Limits

- Values are 10-year means of gridded estimates for a 5 km cell. They are not growing-season values and not station readings.
- CHIRTS-ERA5 is an experimental product of the Climate Hazards Center. It is not the validated CHIRTS-daily record.
- The window 2014 to 2023 describes the recent climate, not the climate when an accession was collected, and not a future climate.
- Production areas are the MapSPAM 2010 pixels with 500 ha or more of cowpea. They describe the West African core well and leave out smaller production areas elsewhere.
- Coordinates were not checked against passport data. 97 lone accessions with unusual climates are listed in `output/cowpea-envelope/isolated-accessions-to-check.csv` and kept out of the shortlist.
- The landrace file carries database identifiers, not accession numbers. The shortlist needs a lookup in Genesys before material is requested.
- A shortlist from climate is a screen. Field trials decide which accessions carry useful adaptation.

## Known issues

- `script/05-sample-crop-production-areas.R` reads the MapSPAM layer for rainfed high-input production (`*_H.tif`), not the layer for all systems (`*_A.tif`). `data/spam-production-areas-sampled-points.csv` has the columns of that sample, and its content fits the high-input layer. For cowpea it holds almost no pixel in Nigeria and 29% of its pixels are in Mozambique. For rice about 1% of its pixels fall in eastern China, the largest producer. No script in the repository writes this file under its present name, so its origin deserves confirmation. The cowpea analysis uses `data/spam-crop-presence.csv`, which comes from the all-systems layer, and reports the other set as a second result (3.4% gaps). The climate envelopes of production areas in the 2024 study (`script/06.1` and `06.2`) use the sample from script 05 and deserve a rerun with the all-systems layer.
- `data/cwr-processed/Cowpea.csv` holds 13,366 records of *Vigna radiata* (mung bean) and 1,564 of *V. vexillata*. Only the 2,309 records of wild *V. unguiculata* belong to the cowpea genepool, and 1,513 of them have coordinates.
- The repository has no licence file yet.

## Glossary

- **Cell.** One square of the climate grid, 0.05° wide, about 5 km. Accessions and production pixels in the same cell share its climate values.
- **Landrace.** A traditional variety kept by farmers. Its collection site tells where it was grown.
- **Climate distance.** How different two cells are in yearly rainfall (on a log scale), day temperature and night temperature, each divided by its spread across the landrace cells. A distance of 1 is one standard deviation.
- **Gap.** A production cell farther from every landrace cell than 0.186. That value is the 95th percentile of the distance between each landrace cell and its nearest neighbour in the collection.
- **Envelope.** The range of climates covered by a set of cells.

## Credits and how to cite

The 2024 study was carried out by Julian Ramirez-Villegas, Kauê de Sousa and Hannes Gaisberger for the Global Crop Diversity Trust. The cowpea analysis was prepared in December 2026 by Kauê de Sousa with Claude (Anthropic), using maniva and its environment data layer. Luigi Guarino's post set the question.

Cite the data sources for any value you use.

- maniva. An open commons for agricultural research. https://doi.org/10.5281/zenodo.24011051
- Youngberg B, de Sousa K. Environmental data access for research. AI-ready tools for weather, soil and elevation. https://doi.org/10.5281/zenodo.25092615
- Funk C et al. (2026). The Climate Hazards Center Infrared Precipitation with Stations, Version 3. Scientific Data 13, 718. Data https://doi.org/10.15780/G2JQ0P
- CHIRTS-ERA5 daily temperature, Climate Hazards Center, redistributed at https://huggingface.co/datasets/CGIAR-CDH/chirts-era5-daily (accessed 17 December 2026)
- Guarino L (2026). Probing the climatic envelope of cowpea. Agricultural Biodiversity Weblog. https://agro.biodiver.se/2026/12/probing-the-climatic-envelope-of-cowpea/
- Ramirez-Villegas J et al. (2022). State of ex situ conservation of landrace groups of 25 major crops. Nature Plants 8, 491-499. https://doi.org/10.1038/s41477-022-01144-8
- Castañeda-Álvarez NP et al. (2016). Global conservation priorities for crop wild relatives. Nature Plants 2, 1-6.
- IFPRI (2019). Global Spatially-Disaggregated Crop Production Statistics Data for 2010 Version 2.0. https://doi.org/10.7910/DVN/PRFF8V

## For AI assistants

Read `AGENTS.md` first. It says which table answers which question and which rules apply to names, maps and colours.
