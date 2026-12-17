# data

Everything the analyses read. Large rasters are not in the repository. `script/README.md` says where they come from.

## Files of the 2024 study

| File | Rows | What it is |
|---|---|---|
| `landrace-processed/<Crop>.csv` | one per accession | Georeferenced landrace records from Ramirez-Villegas et al. (2022) for 11 crop files (Asian and African rice apart) |
| `cwr-processed/<Crop>.csv` | one per record | Crop wild relative records from Castañeda-Álvarez et al. (2016), with and without coordinates |
| `spam-crop-presence.csv` | 2,000 per crop | Pixels drawn at random among MapSPAM 2010 pixels with 500 ha or more of harvested area, all production systems |
| `spam-production-areas-sampled-points.csv` | up to 10,000 per crop | Pixels drawn with probability by harvested area. Its content fits the rainfed high-input layer of MapSPAM, not all systems (see Known issues in the main README) |
| `calib-eco-pars.csv`, `CalibEcoPars.csv`, `EcocropParametersCropType5.csv` | one per crop entry | EcoCrop parameters used for the suitability models |
| `vif-bioclim-selection.csv` | 9 | Bioclimatic variables kept after the variance inflation test |
| `worldclim-cmip6-model-runs.csv` | 40 | Models, scenarios and periods downloaded from WorldClim |
| `mapspam-crop-names.csv` | 10 | Crop names and MapSPAM codes |
| `cropland/global-crop-land.tif` | raster | Global cropland mask |
| `world-map/` | vector | Country borders (Natural Earth) used for maps and country names |

### Columns of `landrace-processed/<Crop>.csv`

| Column | Meaning |
|---|---|
| `Crop_Name`, `crop` | Crop |
| `ensemble` | Landrace group assigned in the source study |
| `Latitude`, `Longitude` | Collection site, WGS84 decimal degrees |
| `status` | `G` for genebank record |
| `database_id` | Identifier in the source compilation, prefixed by the database (`GNS_` Genesys, `iita_`, `wiews_`, `gbif_`, `usda_`). It is not the accession number |
| `source_db` | Database the record came from |
| `predictable`, `used` | Flags of the source study |

### Columns of `cwr-processed/<Crop>.csv` used here

| Column | Meaning |
|---|---|
| `id` | Record identifier |
| `taxon_final` | Taxon name |
| `concept_level` | Genepool level. `Primary` is the crop's own species |
| `final_lat`, `final_lon`, `hascoord` | Coordinates and whether they exist. `\N` marks a missing value |
| `provider_institute_id`, `source` | Provider and record type |

## Files of the cowpea analysis, in `environment/cowpea/`

| File | Rows | What it is |
|---|---|---|
| `accessions.csv` | 9,185 | Landrace and wild cowpea records kept after cleaning, each with its cell |
| `cells.csv` | 5,773 | Grid cells with the number of landraces, wild records and production pixels they hold |
| `cleaning-log.csv` | 18 | Counts at each cleaning step |
| `requests/*.json` | 30 files | The cells in batches of 200, as sent to the environment data server |
| `raw/answer-*.txt` | 31 files | Every answer of the server, as received on 17 December 2026 |
| `raw-check/check-*.txt` | 2 files | A second request for 60 cells, used as a check |
| `climate-2014-2023.csv` | 5,773 | One row per cell with the climate values and the flags below |
| `climate-provenance.json` | | Sources, period, retrieval date and counts |

### Columns of `climate-2014-2023.csv`

| Column | Unit | Meaning |
|---|---|---|
| `id`, `lat`, `lon` | degrees | Cell identifier and centre |
| `n_landrace`, `n_wild`, `n_production`, `n_production_hi` | count | Records in the cell. `n_production` counts all-systems pixels, `n_production_hi` high-input pixels |
| `rain_mm_year` | mm | Mean yearly rainfall 2014 to 2023, CHIRPS v3 |
| `tmax_c`, `tmin_c` | °C | Mean daily maximum and minimum temperature 2014 to 2023, CHIRTS-ERA5 |
| `tmean_c`, `dtr_c` | °C | Their mean and their difference |
| `complete` | | Every day of the period holds a value |
| `water_like` | | Day-night range under 5 °C, the sign of a water or coastal cell |
| `usable` | | Complete and not water-like |

Values are gridded estimates for the cell, not station readings.

## Tips for new files

Keep file names in lowercase with `-` between words. Put raw files that still need cleaning in a `raw` subfolder. Document big files that cannot be stored here and give a persistent link.
