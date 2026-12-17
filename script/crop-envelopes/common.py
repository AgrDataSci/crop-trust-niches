"""Shared settings for the climate envelope analysis of all crops in the repository.

Every script in this folder imports from here. Paths are relative to the repository root.
"""

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
ENV = DATA / "environment" / "all-crops"       # cells and climate fetched through the maniva environment layer
OUT = ROOT / "output" / "crop-envelopes"       # one folder of result tables and figures per crop
DOCS = ROOT / "docs"                           # website

GRID = 0.05                # degrees, the CHIRPS v3 and CHIRTS-ERA5 grid
RECENT = ("2014-01-01", "2023-12-31")   # the window used by Guarino (2026)
SHARED_COORD = 10          # a coordinate carrying this many accessions or more is treated as a place centroid
SEED = 20261217
WATER_DTR = 5.0            # °C, a cell with a smaller day-night range is treated as water (rule of Guarino 2026)
GAP_QUANTILE = 0.95        # a production cell is a gap beyond this quantile of distances inside the collection
N_SHORTLIST = 50
ARID_MM = 250              # collection cells drier than this are not eligible for the shortlist
SEASON_MONTHS = 4          # length of the wettest window used as the rainy season

# ColorBrewer Dark2 by role, colour-blind safe (maniva standard)
COL = {"landrace": "#1b9e77", "wild": "#7570b3", "production": "#d95f02", "neutral": "#666666"}

# slug, name, file name in data/landrace-processed and data/cwr-processed, MapSPAM code in
# data/spam-crop-presence.csv (None when MapSPAM has no layer), genepool level kept for wild relatives
# (the closest level the file holds), taxa left out of the wild set because they are cultivated.
CROPS = pd.DataFrame(
    [
        ("african-rice", "African rice", "Oryza glaberrima", "African rice", None, "Primary", ["Oryza_glaberrima"]),
        ("chickpea", "Chickpea", "Cicer arietinum", "Chickpea", "chic", "Primary", []),
        ("common-bean", "Common bean", "Phaseolus vulgaris", "Common bean", "bean", "Primary", []),
        ("cowpea", "Cowpea", "Vigna unguiculata", "Cowpea", "cowp", "Primary", []),
        ("maize", "Maize", "Zea mays", "Maize", "maiz", "Primary", []),
        ("pigeonpea", "Pigeonpea", "Cajanus cajan", "Pigeonpea", "pige", "Secondary", []),
        ("potato", "Potato", "Solanum tuberosum", "Potato", "pota", "Primary", []),
        ("rice", "Rice", "Oryza sativa", "Rice", "rice", "Primary", ["Oryza_glaberrima"]),
        ("sorghum", "Sorghum", "Sorghum bicolor", "Sorghum", "sorg", "Primary", []),
        ("sweet-potato", "Sweet potato", "Ipomoea batatas", "Sweet potato", "swpo", "Secondary", []),
        ("wheat", "Wheat", "Triticum aestivum and T. durum", "Wheat", "whea", "Primary", []),
    ],
    columns=["slug", "name", "species", "file", "spam", "wild_level", "wild_exclude"],
).set_index("slug")


def cell_centre(v, grid: float = GRID):
    """Centre of the grid cell a coordinate falls in, rounded to 3 decimals."""
    return np.round(np.floor(np.asarray(v, dtype=float) / grid) * grid + grid / 2, 3)


def zscore(df: pd.DataFrame, ref: pd.DataFrame) -> pd.DataFrame:
    """Standardise df with the mean and standard deviation of ref."""
    return (df - ref.mean()) / ref.std(ddof=0)
