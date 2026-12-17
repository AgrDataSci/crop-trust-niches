# script

Two sets of scripts live here. Both are numbered in the order they run.

## Climate envelopes of all crops (2026), in `crop-envelopes/`

Python scripts, numbered in the order they run. Run them from the repository root.

| Script | What it does | Needs the network |
|---|---|---|
| `common.py` | Settings shared by all scripts, including the list of crops | no |
| `01-build-cells.py` | Cleans landrace, wild relative and production records of every crop and assigns them to 0.05° cells | no |
| `02-fetch-climate.py` | Reads daily CHIRPS v3 rainfall and CHIRTS-ERA5 temperature for every cell, 2014 to 2023, and reduces them to monthly and yearly values | yes |
| `03-envelope-gaps-shortlist.py` | Per crop, the envelope, the gaps against production, what wild relatives add, and a shortlist of 50 | no |
| `04-figures.py` | Four figures per crop and one overview, written to `docs/figures/` | no |
| `05-checks.py` | Compares the climate values with the cowpea pilot and every count with its table | no |
| `06-build-site.py` | Builds `docs/index.html` and one page per crop from the result tables | no |

### Method in seven lines

1. Landrace coordinates shared by 10 or more accessions are treated as place centroids and dropped, as in Guarino (2026).
2. Wild relatives are the closest genepool level the file holds (primary for nine crops, secondary for pigeonpea and sweet potato). Cultivated *Oryza glaberrima* is left out of the wild sets.
3. Production cells are the MapSPAM 2010 pixels with 500 ha or more of the crop, all systems, from `data/spam-crop-presence.csv`.
4. Each cell takes its 2014 to 2023 mean rainfall and mean daily maximum and minimum temperature. Cells with a day-night range under 5 °C are set aside as water.
5. Rainfall (log10), day temperature and night temperature are standardised with the landrace cells of the crop. Distance is Euclidean in that space.
6. A production cell is a gap when its nearest landrace cell is farther than the 95th percentile of nearest-neighbour distances among landrace cells. The same is repeated with the climate of the wettest four months.
7. The shortlist takes the landrace cells nearest to clusters of gap cells, then the centre of the envelope, then the cell farthest from those already chosen, until 50.

### Getting climate values

`02-fetch-climate.py` reads the same stores as the environment data layer of maniva (https://github.com/AgrDataSci/environment-data). It reads each block of the stores once and keeps only the cells of the analysis, which makes 59,514 cells with ten years of daily values a matter of minutes. A firewall must allow `dynamical-ucsb-chc-chirps.s3.us-west-2.amazonaws.com`, `huggingface.co` and `us.aws.cdn.hf.co`. Where those hosts are closed, the environment-data server of maniva returns period totals for 200 cells per call, which is how the cowpea pilot was run.

### Adding a crop

Add a row to `CROPS` in `common.py` with the file name in `data/landrace-processed` and `data/cwr-processed`, the MapSPAM code and the genepool level to keep. Then run all steps.

## Cowpea pilot (2026), in `cowpea-envelope/`

The first version of the analysis, for cowpea only, with climate fetched through the environment-data server. Its values are kept as an independent check (`05-checks.py` above). Its website script was replaced by `crop-envelopes/06-build-site.py`.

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
