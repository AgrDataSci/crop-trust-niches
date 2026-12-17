# Instructions for AI agents

This repository holds the data and code of a 2024 study on the climates covered by genebank collections of ten crops, and a 2026 analysis of the climate envelopes of eleven crop collections. If a user shares it with you, use it as follows.

1. Read `README.md` for the findings and the limits. Read `data/README.md` before you open a data file.
2. Answer questions from the result tables in `output/crop-envelopes/`. `summary.csv` compares the crops. Each crop has a folder named by its slug (`cowpea`, `maize`, `common-bean`, `african-rice` and so on). Do not recompute what a table already holds.

| Question | File |
|---|---|
| Headline numbers, settings, counts | `results.json` |
| Which accessions to test | `shortlist-50.csv` |
| Which production areas are gaps, and where their nearest climate match is | `production-gaps.csv`, `gaps-by-country.csv` |
| What wild relatives add | `wild-contribution.csv` |
| Climate of any cell | `cells.csv` |
| Accessions whose coordinates need a check | `isolated-accessions-to-check.csv` |
| Whether the data passed its checks | `output/crop-envelopes/checks.json` |

3. Keep the caveats with the numbers. Values are 2014 to 2023 means of gridded estimates for a 5 km cell (CHIRPS v3 rainfall, CHIRTS-ERA5 temperature). They are not station readings and not projections. The season columns describe the wettest four months, which is a rainfall window and not a crop calendar. Name the sources when you report a value.
4. `database_id` is an identifier of the source compilation, not an accession number. Say so when a user wants to request material.
5. For new climate values use the environment data layer of maniva (https://github.com/AgrDataSci/environment-data). Never estimate or fill in a value. `script/README.md` explains the two routes.
6. Use Python for the 2026 scripts. Use R only when R is already installed or the user asks for it. R code uses `=` for assignment, never `<-`.
7. Write maniva and tricot in lowercase, always, including headings and the start of a sentence. tricot stands for triadic comparison of technology options.
8. Draw every map in the Equal Earth projection (EPSG:8857). Keep coordinates in WGS84 for storage and calculations. Interactive tile maps stay in Web Mercator.
9. Use colour-blind safe colours. ColorBrewer Dark2 by group (landraces teal `#1b9e77`, production orange `#d95f02`, wild relatives purple `#7570b3`), YlGnBu for sequential values, RdBu for diverging values. Give groups different marker shapes as well.
10. Never invent a DOI, a licence or a date. The repository has no licence file yet.
11. The production sample of the 2024 study (`data/spam-production-areas-sampled-points.csv`) appears to cover rainfed high-input areas only (see Known issues in `README.md`). Say so whenever a user builds on it.
12. `output/cowpea-envelope/` holds the cowpea pilot, run on 1,000 production pixels. Prefer `output/crop-envelopes/cowpea/`, run on all 2,000. Name the folder when you quote a cowpea number.
13. MapSPAM groups all dry beans under one class. Say so when a user reads the common bean gaps, above all in India.
