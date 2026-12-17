# crop-trust-niches

**Authors.** Julian Ramirez-Villegas, Kauê de Sousa and Hannes Gaisberger (2024 study). Kauê de Sousa and Marie-Angélique Laporte (2026 analysis). Full credits are in [Authors and attribution](#authors-and-attribution).

Data and code behind the study *Assessing the crop diversity conserved in Article 15 collections for their importance to climate change adaptation* (Ramirez-Villegas, de Sousa and Gaisberger, 2024, final report to the Global Crop Diversity Trust), plus a 2026 analysis of the climate envelopes of eleven crop collections built on the same data.

The repository answers one practical question. Do the places where genebank accessions were collected cover the climates where the crop is grown?

## Start here

You do not need to code to use this work.

1. Open the website in `docs/index.html` (published with GitHub Pages once switched on). It compares the crops and has one page per crop with maps, the gap countries and a list of 50 accessions.
2. Open `output/crop-envelopes/<crop>/shortlist-50.csv` in Excel if you only want an accession list.
3. Ask an AI assistant. Paste the link of this repository into Claude or ChatGPT and ask a question such as "Which maize production areas have no close climate match in the collection?". The assistant reads `AGENTS.md` and answers from the result tables.

Words such as cell, climate distance and gap are explained in the [glossary](#glossary) below.

## What the 2026 analysis found

The analysis follows the blog post by Guarino (2026), [Probing the climatic envelope of cowpea](https://agro.biodiver.se/2026/12/probing-the-climatic-envelope-of-cowpea/), and extends it. It uses the same climate window (2014 to 2023) and the same sources (CHIRPS v3 rainfall and CHIRTS-ERA5 temperature), read with the environment data layer of maniva. It then adds production areas, wild relatives, a rainy-season variant and ten more crops.

A production cell is a gap when no landrace collection site has nearly the same yearly rainfall, day temperature and night temperature.

| Crop | Landrace accessions | Landrace cells | Gap cells | Gap share (95% interval) | With rainy-season climate | Most gaps in | Matching accession within 100 km |
|---|---|---|---|---|---|---|---|
| [Pigeonpea](docs/pigeonpea.html) | 2,560 | 1,216 | 35 of 1,978 | 1.8% (1.2 to 2.4) | 3.0% | India | 70% |
| [Cowpea](docs/cowpea.html) | 7,515 | 3,122 | 37 of 1,998 | 1.9% (1.3 to 2.5) | 5.5% | Niger | 83% |
| [Chickpea](docs/chickpea.html) | 21,367 | 3,806 | 65 of 2,000 | 3.2% (2.5 to 4.0) | 2.9% | India | 82% |
| [Wheat](docs/wheat.html) | 27,683 | 9,538 | 179 of 1,979 | 9.0% (7.8 to 10.3) | 13.9% | United States of America | 41% |
| [Sorghum](docs/sorghum.html) | 13,908 | 4,992 | 252 of 1,992 | 12.7% (11.2 to 14.1) | 10.8% | United States of America | 62% |
| [Sweet potato](docs/sweet-potato.html) | 2,610 | 988 | 270 of 1,912 | 14.1% (12.5 to 15.7) | 3.8% | China | 0% |
| [Maize](docs/maize.html) | 17,487 | 6,878 | 311 of 1,963 | 15.8% (14.3 to 17.4) | 6.1% | China | 27% |
| [Rice](docs/rice.html) | 17,057 | 3,289 | 331 of 1,906 | 17.4% (15.7 to 19.2) | 9.9% | China | 35% |
| [Common bean](docs/common-bean.html) | 8,704 | 2,834 | 426 of 1,966 | 21.7% (19.8 to 23.5) | 26.4% | India | 7% |
| [Potato](docs/potato.html) | 3,318 | 1,096 | 878 of 1,981 | 44.3% (42.1 to 46.4) | 43.4% | China | 6% |
| [African rice](docs/african-rice.html) | 1,296 | 426 | no production layer in MapSPAM | | | | |

How to read the table.

- The gap share is low for cowpea, pigeonpea and chickpea. Their production still sits close to where landraces were collected.
- The share is high where much of today's production lies far from the areas of landrace diversity. Most potato gaps are in China and India, most maize, rice and sweet potato gaps in China, most sorghum and wheat gaps in the United States.
- The shares are comparable in method, not in meaning. The threshold is the spacing inside each collection, so a dense collection sets a stricter bar than a sparse one.
- MapSPAM groups all dry beans under "bean". In India that class holds pulses other than *Phaseolus vulgaris*, which inflates the common bean gaps there.
- The rainy season is the wettest window of four consecutive months. It is a rainfall window, not a crop calendar, and it misses irrigated and cool-season crops.
- Climate similarity is a screen. Trials decide.

### What is different from Guarino (2026)

| Guarino (2026) | This analysis |
|---|---|
| Cowpea accessions of IITA | Landraces of eleven crops from the compilation of Ramirez-Villegas et al. (2022), all source databases |
| Half-degree cells | Cells of 0.05°, the native grid of the climate data |
| Africa | All regions |
| Envelope of the collection | Envelope of the collection, of production areas and of wild relatives, and the gaps between them |
| Yearly means | Yearly means and the wettest four months |
| 50 accessions from the envelope | 50 accessions per crop, with those nearest to the production gaps first |

## Repository map

| Path | What it holds |
|---|---|
| `docs/` | The website (`index.html`, one page per crop, figures) and the introduction of the 2024 report |
| `output/crop-envelopes/` | Result tables per crop and `summary.csv` across crops. Start with `summary.csv`, then `<crop>/results.json` and `<crop>/shortlist-50.csv` |
| `script/crop-envelopes/` | Python scripts of the 2026 analysis, numbered in the order they run |
| `data/environment/all-crops/` | The cells of all crops, their climate and the cleaned accession tables |
| `script/cowpea-envelope/`, `output/cowpea-envelope/`, `data/environment/cowpea/` | The cowpea pilot, which fetched climate through the environment-data server. Its values serve as an independent check of the main analysis |
| `data/landrace-processed/`, `data/cwr-processed/` | Georeferenced landrace and crop wild relative records of the 2024 study |
| `data/spam-*.csv` | Production pixels sampled from MapSPAM 2010 in 2024 |
| `script/*.R` | R scripts of the 2024 study, numbered in the order they run |
| `data/README.md`, `script/README.md` | Data dictionary and script guide |

## The 2024 study in brief

The study covered ten crops (rice, maize, wheat, potato, sweet potato, sorghum, common bean, chickpea, pigeon pea and cowpea). It compared the climate at the collection sites of accessions held under Article 15 of the Plant Treaty with the climate projected for 2050 and 2070 in the areas where each crop is grown. It used WorldClim 2.1 bioclimatic variables, five CMIP6 models and four emission scenarios, MapSPAM 2010 for crop areas and EcoCrop for suitability. The full introduction is in `docs/2024-study-introduction.md`.

The large inputs and outputs of that study are not in the repository (WorldClim layers, MapSPAM rasters, EcoCrop outputs). `script/README.md` lists where each one comes from and which script needs it.

## Reproduce the 2026 analysis

The scripts need Python 3.11 or newer with pandas, numpy, scipy, geopandas, matplotlib, xarray, zarr 3, icechunk, fsspec, aiohttp and pyarrow.

```sh
python script/crop-envelopes/01-build-cells.py              # accessions and production pixels of all crops to grid cells
python script/crop-envelopes/02-fetch-climate.py rain       # daily CHIRPS v3 to monthly values, about 10 minutes
python script/crop-envelopes/02-fetch-climate.py tmax       # daily CHIRTS-ERA5, about 5 minutes
python script/crop-envelopes/02-fetch-climate.py tmin
python script/crop-envelopes/02-fetch-climate.py combine    # one climate table for all cells
python script/crop-envelopes/03-envelope-gaps-shortlist.py  # envelope, gaps, wild relatives, shortlist, per crop
python script/crop-envelopes/04-figures.py                  # figures
python script/crop-envelopes/05-checks.py                   # checks, stops on an error
python script/crop-envelopes/06-build-site.py               # website from the result tables
```

Steps 3 to 6 run offline from the files in the repository. Step 2 downloads from three hosts that a firewall must allow, `dynamical-ucsb-chc-chirps.s3.us-west-2.amazonaws.com`, `huggingface.co` and `us.aws.cdn.hf.co`. Settings such as the period, the gap threshold and the list of crops are in `script/crop-envelopes/common.py`.

## Limits

- Values are 10-year means of gridded estimates for a 5 km cell, not station readings. The rainy-season variant uses the wettest four months, which is a rainfall window and not a crop calendar.
- CHIRTS-ERA5 is an experimental product of the Climate Hazards Center. It is not the validated CHIRTS-daily record. CHIRPS ends at 60° of latitude.
- The window 2014 to 2023 describes the recent climate, not the climate when an accession was collected, and not a future climate.
- Production areas are 2,000 MapSPAM 2010 pixels per crop with 500 ha or more, all production systems. MapSPAM has no layer for African rice, and its bean class covers more than common bean.
- Wild relatives are the closest genepool level each file holds, the primary genepool for nine crops and the secondary for pigeonpea and sweet potato.
- Coordinates were not checked against passport data. 676 lone accessions with unusual climates are listed per crop in `isolated-accessions-to-check.csv` and kept out of the shortlists.
- The landrace files carry database identifiers, not accession numbers. A shortlist needs a lookup in Genesys before material is requested.
- A shortlist from climate is a screen. Field trials decide which accessions carry useful adaptation.

## Checks

- 59,514 cells were read, 58,007 are usable, 1,433 were set aside as water or coast and 74 lack values.
- Two routes gave one answer. 4,944 cowpea cells were fetched through the environment-data server in the pilot and again straight from the stores. The largest difference is 0.037% of yearly rainfall and 0.0005 °C.
- `script/crop-envelopes/05-checks.py` compares every count in `results.json` with the tables and stops on a mismatch.

## Known issues

- `script/05-sample-crop-production-areas.R` reads the MapSPAM layer for rainfed high-input production (`*_H.tif`), not the layer for all systems (`*_A.tif`). `data/spam-production-areas-sampled-points.csv` has the columns of that sample, and its content fits the high-input layer. For cowpea it holds almost no pixel in Nigeria and 29% of its pixels are in Mozambique. For rice about 1% of its pixels fall in eastern China, the largest producer. No script in the repository writes this file under its present name, so its origin deserves confirmation. The cowpea analysis uses `data/spam-crop-presence.csv`, which comes from the all-systems layer, and reports the other set as a second result (3.4% gaps). The climate envelopes of production areas in the 2024 study (`script/06.1` and `06.2`) use the sample from script 05 and deserve a rerun with the all-systems layer.
- The wild relative files mix genepool levels and some cultivated taxa. `data/cwr-processed/Rice.csv` and `African rice.csv` are the same file and hold 15,524 records of cultivated *Oryza glaberrima*. `data/cwr-processed/Cowpea.csv` holds 13,366 records of *Vigna radiata* (mung bean) and 1,564 of *V. vexillata*. Only the 2,309 records of wild *V. unguiculata* belong to the cowpea genepool, and 1,513 of them have coordinates.
- The repository has no licence file yet.

## Glossary

- **Cell.** One square of the climate grid, 0.05° wide, about 5 km. Accessions and production pixels in the same cell share its climate values.
- **Landrace.** A traditional variety kept by farmers. Its collection site tells where it was grown.
- **Climate distance.** How different two cells are in yearly rainfall (on a log scale), day temperature and night temperature, each divided by its spread across the landrace cells. A distance of 1 is one standard deviation.
- **Gap.** A production cell farther from every landrace cell than a threshold. The threshold is the 95th percentile of the distance between each landrace cell and its nearest neighbour in the collection, so each crop has its own (0.13 for wheat to 0.51 for African rice).
- **Envelope.** The range of climates covered by a set of cells.

## Authors and attribution

### The 2024 study

Julian Ramirez-Villegas, Kauê de Sousa and Hannes Gaisberger, Alliance of Bioversity International and CIAT. They designed and carried out the study and wrote its final report for the Global Crop Diversity Trust (28 February 2024). The cleaned landrace and wild relative tables, the production samples and the R scripts in this repository are their work.

> Ramirez-Villegas J, de Sousa K, Gaisberger H (2024). Assessing the crop diversity conserved in Article 15 collections for their importance to climate change adaptation. Final report submitted to the Global Crop Diversity Trust. Alliance of Bioversity International and CIAT.

### The 2026 analysis

Kauê de Sousa and Marie-Angélique Laporte, Alliance of Bioversity International and CIAT, prepared the climate envelopes, the gap analysis and the website in December 2026, with Claude (Anthropic) as AI assistant, on the data of the 2024 study. The approach follows Luigi Guarino, who set the question and the method for cowpea in his blog post. Brayden Youngberg and Kauê de Sousa built the environment data layer of maniva that supplied the climate.

To cite this repository, name the 2024 report above and the repository address. It has no DOI and no licence file yet.

> de Sousa K, Laporte M-A (2026). crop-trust-niches. Climate envelopes of crop collections and their gaps against production areas. Alliance of Bioversity International and CIAT. https://github.com/AgrDataSci/crop-trust-niches

### Data and tools this work rests on

Cite the source of any value you use.

| What | Authors and reference |
|---|---|
| The question and the cowpea method | Guarino L (2026). Probing the climatic envelope of cowpea. Agricultural Biodiversity Weblog. https://agro.biodiver.se/2026/12/probing-the-climatic-envelope-of-cowpea/ |
| Landrace records | Ramirez-Villegas J et al. (2022). State of ex situ conservation of landrace groups of 25 major crops. Nature Plants 8, 491-499. https://doi.org/10.1038/s41477-022-01144-8 |
| Wild relative records | Castañeda-Álvarez NP et al. (2016). Global conservation priorities for crop wild relatives. Nature Plants 2, 1-6. |
| Production areas | IFPRI (2019). Global Spatially-Disaggregated Crop Production Statistics Data for 2010 Version 2.0 (MapSPAM). https://doi.org/10.7910/DVN/PRFF8V |
| Rainfall | Funk C et al. (2026). The Climate Hazards Center Infrared Precipitation with Stations, Version 3. Scientific Data 13, 718. Data https://doi.org/10.15780/G2JQ0P |
| Temperature | CHIRTS-ERA5 daily temperature, Climate Hazards Center, University of California Santa Barbara, redistributed at https://huggingface.co/datasets/CGIAR-CDH/chirts-era5-daily (accessed 17 December 2026). Method in Funk C et al. (2019), Journal of Climate. |
| Access to the climate data | Youngberg B, de Sousa K. Environmental data access for research. AI-ready tools for weather, soil and elevation. https://doi.org/10.5281/zenodo.25092615 |
| Framework | maniva. An open commons for agricultural research. https://doi.org/10.5281/zenodo.24011051 |

The accessions themselves were collected, conserved and documented by genebanks and their partners, and reached the compilations above through Genesys, WIEWS, GBIF, USDA and the CGIAR genebanks (AfricaRice, CIAT, CIMMYT, CIP, ICARDA, ICRISAT, IITA and IRRI). Their work is the base of every number here.

## For AI assistants

Read `AGENTS.md` first. It says which table answers which question and which rules apply to names, maps and colours.
