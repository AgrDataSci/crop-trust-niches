# output/cowpea-envelope

Results of the cowpea climate envelope analysis, written by `script/cowpea-envelope/`. Climate values are 2014 to 2023 means from CHIRPS v3 and CHIRTS-ERA5, fetched on 17 December 2026 through the environment data layer of maniva.

| File | One row per | Main columns |
|---|---|---|
| `results.json` | | Every number quoted in the README and on the website, with the settings |
| `shortlist-50.csv` | chosen accession | `order` of selection, `database_id`, `source_db`, coordinates, `country`, `role`, climate, `others_in_cell` |
| `production-gaps.csv` | production cell | climate, `d_collection` (climate distance to the nearest landrace cell), `gap`, `main_difference`, the nearest cell and its distance in km, `match_km` (distance to the nearest landrace cell with a matching climate) |
| `gap-summary.csv` | region | production cells, gaps, share |
| `wild-contribution.csv` | wild cowpea cell | taxa, climate, `d_landrace`, `beyond_landraces` |
| `envelope-summary.csv` | group and variable | quantiles |
| `joint-extremes.csv` | corner of the African envelope | cells, accessions, main countries |
| `isolated-accessions-to-check.csv` | lone accession with an unusual climate | identifier, coordinates, climate |
| `cells.csv` | cell | all climate values, standardised values, principal components, flags and distances |
| `checks.json`, `cells-unlike-neighbours.csv` | | results of the checks |
| `fig1-map.png` to `fig5-shortlist.png` | | figures, also in `docs/figures/` |

Regions follow the United Nations subregions of the border file, so Mozambique, Malawi, Zambia and Zimbabwe count as East Africa and Sudan as North Africa.
