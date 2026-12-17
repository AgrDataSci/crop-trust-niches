# script

Two sets of scripts live here. Both are numbered in the order they run.

## Cowpea climate envelope (2026), in `cowpea-envelope/`

Python. Run each script from the repository root.

| Script | What it does | Reads | Writes |
|---|---|---|---|
| `common.py` | Settings shared by all steps (crop, period, thresholds, colours) | | |
| `01-build-cells.py` | Cleans the cowpea records, draws the production pixels, snaps everything to the 0.05° grid | `data/landrace-processed`, `data/cwr-processed`, `data/spam-*.csv` | `data/environment/cowpea/accessions.csv`, `cells.csv`, `requests/` |
| `02-read-climate.py` | Reads the answers of the environment data server into one table and checks they are complete | `data/environment/cowpea/raw/` | `climate-2014-2023.csv`, `climate-provenance.json` |
| `03-envelope-gaps-shortlist.py` | Envelope, extremes, gap analysis, wild relatives, shortlist | the two tables above | `output/cowpea-envelope/*.csv`, `results.json` |
| `04-figures.py` | Five figures | `output/cowpea-envelope/` | `output/cowpea-envelope/fig*.png`, `docs/figures/` |
| `05-checks.py` | Second request, table consistency, coherence with neighbouring cells | all of the above | `checks.json`, `cells-unlike-neighbours.csv` |
| `06-build-site.py` | Fills the website with the numbers and tables of the results | `output/cowpea-envelope/` | `docs/index.html` |

### Method in six lines

1. Landrace coordinates shared by 10 or more accessions are treated as place centroids and dropped, as in Luigi Guarino's analysis.
2. Each record takes the climate of its 0.05° cell. Rainfall is the yearly mean of CHIRPS v3 and temperature the mean daily maximum and minimum of CHIRTS-ERA5, both for 2014 to 2023.
3. Cells with a day-night range under 5 °C are treated as water and left out.
4. Climate distance is Euclidean in log rainfall, day temperature and night temperature, each standardised with the landrace cells.
5. A production cell is a gap when its distance to the nearest landrace cell exceeds the 95th percentile of the nearest-neighbour distances inside the collection.
6. The shortlist takes the landrace cell nearest to each cluster of gaps, then adds cells by farthest-point selection until 50 are chosen. Sites under 250 mm per year and lone outliers are not eligible.

### Getting climate values for new cells

The values come from the environment data layer of maniva, https://github.com/AgrDataSci/environment-data.

- On a computer with open internet, use its scripts. `skills/chirps-rainfall/scripts/fetch.py` and `skills/chirts-temperature/scripts/fetch.py` take a CSV with `id`, `lat`, `lon` (the columns of `cells.csv`) and a period, and return daily values. Daily values also open the way to growing-season windows and to the climatrends indices of its `climate-hazards` skill.
- Inside an AI assistant whose network blocks the data stores, use the environment-data connector. Its `daily_weather` tool with `summary` set to `total` returns one row per cell for a period. The files in `requests/` are ready for it, 200 cells at a time. Save each answer in `raw/` as `answer-<first id>-<last id>.txt`. This is how the values in the repository were fetched.

### Running it for another crop

Change `CROP` and `SPAM_CODE` in `common.py`, point `ENV` and `OUT` to new folders, run step 1 and fetch the climate values for the new cells. The wild relative filter in step 1 keeps the primary genepool, which suits cowpea. Check it for each crop.

## The 2024 study, R scripts in this folder

| Script | What it does | Needs, not in the repository |
|---|---|---|
| `01-download-worldclim-data.R` | Downloads WorldClim 2.1 bioclimatic layers, historical and CMIP6 | writes `data/wc2.1-global/` |
| `01.1-move-spam-files.R` | Arranges the MapSPAM 2010 v2.0 rasters | `data/SPAM/` from https://doi.org/10.7910/DVN/PRFF8V |
| `01.2-spam-presence-coords.R` | Draws 2,000 pixels per crop with 500 ha or more (all systems) | `data/SPAM/` |
| `01.3-variable-selection.R` | Selects bioclimatic variables by variance inflation | `data/wc2.1-global/` |
| `02-model-suitability-areas.R` | EcoCrop suitability, historical and future | `data/wc2.1-global/` |
| `03-prossess-and-combine-modelled-layers.R` | Combines model layers into change in suitability | `output/ecocrop/` |
| `04-plot-maps-change-suitability.R` | Maps of suitability change | `output/change-suitability/` |
| `05-sample-crop-production-areas.R` | Draws the production sample by harvested area. It reads the rainfed high-input layer (`*_H.tif`), see Known issues in the main README | `data/SPAM/`, `output/` |
| `06.1`, `06.2-assess-multidimentional-conditions.R` | Climate envelopes of production areas (PCA) | `data/wc2.1-global/` |
| `07.1`, `07.2-characterize-accessions.R` | Climate envelopes of accessions | `data/wc2.1-global/` |
| `08-cluster-accessions.R` | Clusters accessions by climate | outputs of step 7 |
| `09-gap-analysis.R`, `09.2-gap-analysis.R` | Matches production areas to accession clusters | outputs of steps 5 and 8 |
| `helper-01-functions.R` | Shared functions | |
| `old/` | Earlier versions kept for reference | |

R code in this repository uses `=` for assignment.
