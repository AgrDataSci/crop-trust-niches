"""Shared settings for the cowpea climate envelope analysis.

Every script in this folder imports from here, so a change of crop, period or
threshold is made once. Paths are relative to the repository root.
"""

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
ENV = DATA / "environment" / "cowpea"          # values fetched from the maniva environment layer
OUT = ROOT / "output" / "cowpea-envelope"      # result tables and figures
DOCS = ROOT / "docs"                           # website

CROP = "Cowpea"            # file name in data/landrace-processed and data/cwr-processed
SPAM_CODE = "cowp"         # crop code in data/spam-production-areas-sampled-points.csv
GRID = 0.05                # degrees, the CHIRPS v3 and CHIRTS-ERA5 grid
RECENT = ("2014-01-01", "2023-12-31")   # the window used by Guarino (2026)
SHARED_COORD = 10          # a coordinate carrying this many accessions or more is treated as a place centroid
N_PRODUCTION = 1000        # production pixels drawn from each of the two production files in data/
SEED = 20261217
WATER_DTR = 5.0            # °C, a cell with a smaller day-night range is treated as water (rule of Guarino 2026)
GAP_QUANTILE = 0.95        # a production cell is a gap beyond this quantile of distances inside the collection
N_SHORTLIST = 50

# ColorBrewer Dark2 by role, colour-blind safe (maniva standard)
COL = {"landrace": "#1b9e77", "wild": "#7570b3", "production": "#d95f02", "neutral": "#666666"}


def cell_centre(v, grid: float = GRID):
    """Centre of the grid cell a coordinate falls in, rounded to 3 decimals."""
    return np.round(np.floor(np.asarray(v, dtype=float) / grid) * grid + grid / 2, 3)


def read_points() -> pd.DataFrame:
    return pd.read_csv(ENV / "cells.csv", dtype={"id": str})


def zscore(df: pd.DataFrame, ref: pd.DataFrame) -> pd.DataFrame:
    """Standardise df with the mean and standard deviation of ref."""
    return (df - ref.mean()) / ref.std(ddof=0)
