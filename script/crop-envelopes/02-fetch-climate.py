"""Step 2. Fetch daily rainfall and temperature for every cell and reduce them to monthly values.

Sources, the same as the environment data layer of maniva (https://github.com/AgrDataSci/environment-data)
    rain        CHIRPS v3 daily rainfall, 0.05 degree, Icechunk store on S3 (dynamical.org)
    tmax, tmin  CHIRTS-ERA5 daily temperature, 0.05 degree, Zarr store on Hugging Face (CGIAR-CDH)

The stores are read block by block, each block once, and only the cells of the analysis are kept. Every block is
saved in .cache/ as soon as it is read, so an interrupted run resumes where it stopped.

    python script/crop-envelopes/02-fetch-climate.py rain
    python script/crop-envelopes/02-fetch-climate.py tmax
    python script/crop-envelopes/02-fetch-climate.py tmin
    python script/crop-envelopes/02-fetch-climate.py combine     writes the tables in data/environment/all-crops/

Hosts a firewall must allow: dynamical-ucsb-chc-chirps.s3.us-west-2.amazonaws.com, huggingface.co, us.aws.cdn.hf.co
"""

import datetime as dt
import json
import sys
import time
import warnings
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from common import ENV, RECENT, ROOT, WATER_DTR

warnings.filterwarnings("ignore")
CACHE = ROOT / ".cache" / "crop-envelopes"
HF = "https://huggingface.co/datasets/CGIAR-CDH/chirts-era5-daily/resolve/main/chirts-era5-daily.zarr"
THREADS = 8
days = pd.date_range(*RECENT, freq="D")
month_id = ((days.year - days.year[0]) * 12 + days.month - 1).values      # 0 to 119
N_MONTH = int(month_id.max()) + 1


def open_array(var):
    import zarr

    if var == "rain":
        import icechunk

        storage = icechunk.s3_storage(bucket="dynamical-ucsb-chc-chirps", prefix="ucsb-chc-chirps-analysis-final/v0.1.0.icechunk", region="us-west-2", anonymous=True)
        g = zarr.open_group(icechunk.Repository.open(storage).readonly_session("main").store, mode="r")
        return g["precipitation_surface"], g["latitude"][:], g["longitude"][:], g["time"], 86400.0   # kg m-2 s-1 to mm/day
    g = zarr.open_group(HF, mode="r", storage_options={"client_kwargs": {"trust_env": True}})
    a = g["Tmax" if var == "tmax" else "Tmin"]
    assert float(a.attrs.get("add_offset", 0)) == 0, "the store's packing changed"
    return a, g["lat"][:], g["lon"][:], g["time"], float(a.attrs.get("scale_factor", 1.0))   # packed integers to °C


def time_axis(tvar):
    import xarray as xr

    return pd.DatetimeIndex(xr.coding.times.decode_cf_datetime(tvar[:], tvar.attrs["units"], tvar.attrs.get("calendar", "standard")))


def fetch(var):
    arr, lat, lon, tvar, scale = open_array(var)
    t = time_axis(tvar)
    i0, i1 = t.get_loc(days[0]), t.get_loc(days[-1]) + 1
    assert i1 - i0 == len(days), "the store does not hold every day of the period"
    cells = pd.read_csv(ENV / "cells.csv")
    step = abs(float(lat[1] - lat[0]))
    li = np.round((lat[0] - cells.lat.values) / step).astype(int)       # latitude runs north to south
    lj = np.round((cells.lon.values - lon[0]) / step).astype(int)
    on = (li >= 0) & (li < len(lat)) & (lj >= 0) & (lj < len(lon))
    assert np.abs(lat[li[on]] - cells.lat.values[on]).max() < 1e-3 and np.abs(lon[lj[on]] - cells.lon.values[on]).max() < 1e-3
    fill = arr.fill_value if arr.fill_value is not None else np.nan
    ct, cy, cx = arr.chunks
    tiles = pd.DataFrame({"k": np.arange(len(cells))[on], "ty": li[on] // cy, "tx": lj[on] // cx, "y": li[on] % cy, "x": lj[on] % cx})
    tchunks = range(i0 // ct, (i1 - 1) // ct + 1)
    out = CACHE / var
    out.mkdir(parents=True, exist_ok=True)
    tasks = [(ty, tx, tc) for (ty, tx), _ in tiles.groupby(["ty", "tx"]) for tc in tchunks if not (out / f"{ty}-{tx}-{tc}.npy").exists()]
    print(f"{var}: {on.sum()} cells on the grid, {(~on).sum()} off it, {tiles.groupby(['ty','tx']).ngroups} tiles, {len(tasks)} blocks to read", flush=True)
    groups = {k: g for k, g in tiles.groupby(["ty", "tx"])}

    def one(ty, tx, tc):
        a, b = max(tc * ct, i0), min((tc + 1) * ct, i1)
        g = groups[(ty, tx)]
        for attempt in range(6):
            try:
                block = arr[a:b, ty * cy : (ty + 1) * cy, tx * cx : (tx + 1) * cx]
                break
            except Exception as exc:  # network hiccup: wait and read the block again
                if attempt == 5:
                    raise
                time.sleep(5 * (attempt + 1))
        raw = block[:, g.y.values, g.x.values].astype("float32")
        raw[(raw == fill) | ~np.isfinite(raw)] = np.nan
        v = raw * scale
        tmp = out / f"{ty}-{tx}-{tc}.tmp.npy"
        np.save(tmp, v)
        tmp.rename(out / f"{ty}-{tx}-{tc}.npy")

    t0 = time.time()
    with ThreadPoolExecutor(THREADS) as ex:
        futs = [ex.submit(one, *k) for k in tasks]
        for n, f in enumerate(as_completed(futs), 1):
            f.result()
            if n % 200 == 0 or n == len(futs):
                print(f"  {n}/{len(futs)} blocks, {time.time() - t0:.0f} s", flush=True)

    # assemble: per cell and month, the sum (rain) or mean (temperature) and the number of days with a value
    val = np.full((len(cells), N_MONTH), np.nan, "float32")
    cnt = np.zeros((len(cells), N_MONTH), "int16")
    for (ty, tx), g in groups.items():
        v = np.concatenate([np.load(out / f"{ty}-{tx}-{tc}.npy") for tc in tchunks], axis=0)      # days by cells
        ok = np.isfinite(v)
        s = np.zeros((N_MONTH, v.shape[1]), "float64")
        c = np.zeros((N_MONTH, v.shape[1]), "int32")
        np.add.at(s, month_id, np.where(ok, v, 0))
        np.add.at(c, month_id, ok)
        cnt[g.k.values] = c.T
        with np.errstate(invalid="ignore"):
            val[g.k.values] = (s if var == "rain" else s / c).T
    val[cnt == 0] = np.nan
    np.save(CACHE / f"{var}-monthly.npy", val)
    np.save(CACHE / f"{var}-days.npy", cnt)
    json.dump({"var": var, "retrieved": dt.date.today().isoformat(), "cells_on_grid": int(on.sum()), "blocks": len(groups) * len(tchunks)}, open(CACHE / f"{var}-meta.json", "w"))
    print(f"{var}: done, {np.isfinite(val).all(axis=1).sum()} cells complete", flush=True)


def combine():
    cells = pd.read_csv(ENV / "cells.csv")
    m = {v: np.load(CACHE / f"{v}-monthly.npy") for v in ("rain", "tmax", "tmin")}
    d = {v: np.load(CACHE / f"{v}-days.npy") for v in ("rain", "tmax", "tmin")}
    meta = {v: json.load(open(CACHE / f"{v}-meta.json")) for v in m}
    n_days = np.bincount(month_id, minlength=N_MONTH)
    full = {v: (d[v] == n_days).all(axis=1) for v in m}
    years = N_MONTH / 12
    out = cells.copy()
    out["rain_mm_year"] = m["rain"].sum(axis=1) / years
    for v in ("tmax", "tmin"):   # mean of the daily values over the period
        out[f"{v}_c"] = (m[v] * d[v]).sum(axis=1) / d[v].sum(axis=1)
    for v in m:
        out.loc[~full[v], "rain_mm_year" if v == "rain" else f"{v}_c"] = np.nan
    yearly = m["rain"].reshape(len(cells), -1, 12).sum(axis=2)
    out["rain_cv_pct"] = yearly.std(axis=1) / yearly.mean(axis=1) * 100
    # climatology by calendar month, then the wettest window of consecutive months as the rainy season
    from common import SEASON_MONTHS

    clim = {v: np.nanmean(m[v].reshape(len(cells), -1, 12), axis=1) for v in m}
    r2 = np.concatenate([clim["rain"], clim["rain"][:, : SEASON_MONTHS - 1]], axis=1)
    win = np.stack([r2[:, k : k + SEASON_MONTHS].sum(axis=1) for k in range(12)], axis=1)
    start = np.where(np.isfinite(win).all(axis=1), np.nanargmax(np.nan_to_num(win, nan=-1), axis=1), 0)
    idx = (start[:, None] + np.arange(SEASON_MONTHS)) % 12
    out["season_start_month"] = start + 1
    out["season_rain_mm"] = np.take_along_axis(clim["rain"], idx, 1).sum(axis=1)
    out["season_tmax_c"] = np.take_along_axis(clim["tmax"], idx, 1).mean(axis=1)
    out["season_tmin_c"] = np.take_along_axis(clim["tmin"], idx, 1).mean(axis=1)
    out["season_rain_share_pct"] = out.season_rain_mm / out.rain_mm_year * 100
    complete = out[["rain_mm_year", "tmax_c", "tmin_c"]].notna().all(axis=1)
    out.loc[~complete, [c for c in out.columns if c.startswith("season") or c == "rain_cv_pct"]] = np.nan
    out["water_like"] = complete & ((out.tmax_c - out.tmin_c) < WATER_DTR)
    out["usable"] = complete & ~out.water_like
    out.round(3).to_csv(ENV / "climate-2014-2023.csv", index=False)
    mon = cells[["id"]].copy()
    for v, unit in (("rain", "mm"), ("tmax", "c"), ("tmin", "c")):
        for k in range(12):
            mon[f"{v}_{unit}_{k + 1:02d}"] = np.round(clim[v][:, k], 2).astype("float32")
    mon.to_parquet(ENV / "climate-monthly-means-2014-2023.parquet", index=False, compression="zstd")
    prov = {
        "sources": {
            "rain": "CHIRPS v3 daily rainfall, 0.05 degree grid, Icechunk store s3://dynamical-ucsb-chc-chirps/ucsb-chc-chirps-analysis-final/v0.1.0.icechunk",
            "tmax, tmin": "CHIRTS-ERA5 daily temperature, 0.05 degree grid, " + HF,
        },
        "period": " to ".join(RECENT), "days_in_period": int(len(days)), "retrieved": {v: meta[v]["retrieved"] for v in meta},
        "cells_asked": int(len(cells)), "cells_complete": int(complete.sum()), "cells_without_all_values": int((~complete).sum()),
        "cells_water_like": int(out.water_like.sum()), "cells_usable": int(out.usable.sum()),
        "note": "Values are gridded estimates for the 0.05 degree cell, not station readings. rain_mm_year is the period total divided by "
        "the period length in years. tmax_c and tmin_c are means of the daily values. A cell with any missing day in a variable has no value for it. "
        "The season is the wettest window of consecutive calendar months in the monthly means.",
    }
    json.dump(prov, open(ENV / "climate-provenance.json", "w"), indent=1)
    print(json.dumps(prov, indent=1))


if __name__ == "__main__":
    combine() if sys.argv[1] == "combine" else fetch(sys.argv[1])
