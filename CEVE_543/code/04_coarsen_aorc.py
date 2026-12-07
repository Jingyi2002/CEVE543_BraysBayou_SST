"""Block-average native AORC v1.1 (1/120 deg) to 1/30 deg (4x4 cells, ~3.2 x 3.7 km) and
write (a) yearly hourly stacks for analysis and (b) daily RainyDay input files.

QC (aorc_qc.py) is applied to native values first. Hourly resolution is preserved.
A coarse cell is NaN unless all 16 native cells are valid,
so coastal/ocean cells never enter transposition ("complete rainfall coverage").
Timestamps are converted to hour-ending UTC using AORC_TO_HOUR_ENDING_H, the offset
established in 03_qc_time_alignment.py.

Outputs
  data/processed/aorc30/aorc30_hourly_<year>.nc       precip (time, latitude, longitude) [mm]
  data/processed/rainyday_input/<year>/AORC30.<YYYYMMDD>.nc
        precrate [mm/h], 24 steps per file, hour-ending 01:00 ... 00:00 (+1 day)

Usage: python 04_coarsen_aorc.py 2002 2003 ...
"""
import sys

import numpy as np
import pandas as pd
import xarray as xr

import config as C
from aorc_qc import qc_hours

# AORC v1.1 Zarr time + offset = hour-ending UTC (set from QC; see tables/intermediate/qc_time_alignment_*)
AORC_TO_HOUR_ENDING_H = int(open(C.INTER / "aorc_time_offset_hours.txt").read().strip())

F = C.COARSEN


def coarsen(arr):
    t, ny, nx = arr.shape
    b = arr.reshape(t, ny // F, F, nx // F, F)
    return b.mean(axis=(2, 4))          # NaN propagates: any missing native cell -> NaN


def first_hour_next_year(year):
    nxt = C.RAW / "aorc_native" / str(year + 1)
    f = sorted(nxt.glob(f"aorc_v11_{year + 1}01*.nc"))[0]
    ds = xr.open_dataset(f).isel(time=slice(0, 1))
    v = ds["APCP_surface"].values.astype("float32")
    qc_hours(v)
    return v, ds.time.values


def process(year):
    files = sorted((C.RAW / "aorc_native" / str(year)).glob("aorc_v11_??????.nc"))
    if len(files) != 12:
        raise RuntimeError(f"{year}: expected 12 monthly files, found {len(files)}")
    parts, times = [], []
    for f in files:
        ds = xr.open_dataset(f)
        v = ds["APCP_surface"].values.astype("float32")
        qc_hours(v)                      # AORC QC (aorc_qc.py): flagged values -> NaN
        parts.append(coarsen(v))
        times.append(ds.time.values)
        lat = ds.latitude.values
        lon = ds.longitude.values
    # hour-ending convention: year = hours ending Jan 1 01:00 ... Jan 1 00:00 of next year
    v1, t1 = first_hour_next_year(year)
    parts.append(coarsen(v1)); times.append(t1)
    rain = np.concatenate(parts, axis=0)[1:]
    time = (np.concatenate(times) + np.timedelta64(AORC_TO_HOUR_ENDING_H, "h"))[1:]
    assert pd.Timestamp(time[0]) == pd.Timestamp(f"{year}-01-01 01:00")
    assert np.all(np.diff(time) == np.timedelta64(1, "h"))
    clat = lat.reshape(-1, F).mean(axis=1)
    clon = lon.reshape(-1, F).mean(axis=1)

    out = C.PROC / "aorc30" / f"aorc30_hourly_{year}.nc"
    out.parent.mkdir(parents=True, exist_ok=True)
    da = xr.DataArray(rain, coords={"time": time, "latitude": clat, "longitude": clon},
                      dims=("time", "latitude", "longitude"), name="precip",
                      attrs={"units": "mm", "long_name": "hour-ending accumulated precipitation",
                             "source": "AORC v1.1 block-averaged 4x4 to 1/30 deg"})
    da.to_dataset().to_netcdf(out, encoding={"precip": {"zlib": True, "complevel": 4,
                                                        "chunksizes": (24, len(clat), len(clon))}})

    # RainyDay daily files: date D holds hours ending D 01:00 ... D+1 00:00
    rdir = C.PROC / "rainyday_input" / str(year)
    rdir.mkdir(parents=True, exist_ok=True)
    tser = pd.DatetimeIndex(time)
    day_of = (tser - pd.Timedelta(minutes=1)).normalize()
    for d in pd.date_range(f"{year}-01-01", f"{year}-12-31", freq="D"):
        sel = np.where(day_of == d)[0]
        if len(sel) == 0:
            continue
        sub = xr.Dataset(
            {"precrate": (("time", "latitude", "longitude"), rain[sel],
                          {"units": "mm/h", "long_name": "hourly precipitation rate"})},
            coords={"time": time[sel], "latitude": clat, "longitude": clon})
        sub.to_netcdf(rdir / f"AORC30.{d:%Y%m%d}.nc",
                      encoding={"precrate": {"zlib": True, "complevel": 4}})
    print(f"{year}: {rain.shape}, first={time[0]}, last={time[-1]}", flush=True)


if __name__ == "__main__":
    for y in sys.argv[1:]:
        process(int(y))
