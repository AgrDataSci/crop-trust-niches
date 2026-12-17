# output/crop-envelopes

Result tables of the 2026 analysis, written by `script/crop-envelopes/03-envelope-gaps-shortlist.py`.

| File | What it holds |
|---|---|
| `summary.csv` | One row per crop with the headline numbers |
| `checks.json` | Result of the checks in `05-checks.py` |
| `<crop>/results.json` | Every number quoted on the crop's web page, with counts and settings |
| `<crop>/cells.csv` | Usable cells of the crop with climate, country, standardised values and distances |
| `<crop>/envelope-summary.csv` | Quantiles of rainfall and temperature for landrace, wild and production cells |
| `<crop>/production-gaps.csv` | Each production cell, its distance to the nearest landrace cell, gap or not, and where the nearest match is |
| `<crop>/gaps-by-country.csv` | Production cells and gaps per country |
| `<crop>/wild-contribution.csv` | Wild relative cells and their distance to the landrace envelope |
| `<crop>/shortlist-50.csv` | Fifty accessions that face the gaps and span the envelope |
| `<crop>/isolated-accessions-to-check.csv` | Lone accessions whose climate is far from every other one, for a coordinate check |

African rice has no production tables, since MapSPAM has no layer for it. Figures are in `docs/figures/<crop>/`. Distances are in standard deviations of the landrace cells of the crop.
