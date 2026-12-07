"""Convert HCFCD 5-minute rainfall workbooks (one per year, two half-year sheets) to
hourly accumulations.

Input  : data/gauges/Historial Rainfall Data/<year> 5 min.xlsx
         header row 9 ("data_time_utc", "<site>_<sensor>", ...); values in inches; blank = missing
Output : data/processed/gauges/hcfcd_hourly_<year>.nc with
         precip(time, sensor) [mm] and n5(time, sensor) = number of valid 5-min values (0-12)

Time convention: a 5-min row labelled t is treated as the interval [t, t+5 min) (the sheet
bounds are 00:00:00 to 23:59:59, so the 00:00 row belongs to the sheet's first interval).
Hourly values are labelled at the END of the hour, matching AORC's hour-ending convention:
hour H covers rows labelled H-60min ... H-5min. The final alignment against AORC is
verified empirically in 03_qc_time_alignment.py.

Usage: python 02_hcfcd_to_hourly.py 2002 2003 ...
"""
import sys
import time

import numpy as np
import pandas as pd
import xarray as xr

import config as C

SRC = C.GAUGES / "Historial Rainfall Data"
OUT = C.PROC / "gauges"


def find_file(year):
    hits = [p for p in SRC.glob(f"{year} 5*.xlsx")]
    if len(hits) != 1:
        raise FileNotFoundError(f"{year}: {hits}")
    return hits[0]


def read_sheet(path, sheet):
    df = pd.read_excel(path, sheet_name=sheet, header=8, engine="calamine", dtype=str)
    df = df.rename(columns={df.columns[0]: "time"})
    df = df[df["time"].notna() & (df["time"] != "")]
    t = pd.to_datetime(df["time"], format="mixed")
    vals = df.drop(columns="time").replace("", np.nan).apply(pd.to_numeric, errors="coerce")
    vals.index = t
    return vals.astype("float32")


def convert(year):
    out = OUT / f"hcfcd_hourly_{year}.nc"
    if out.exists():
        print(f"{year}: exists")
        return
    t0 = time.time()
    path = find_file(year)
    xl = pd.ExcelFile(path, engine="calamine")
    five = pd.concat([read_sheet(path, s) for s in xl.sheet_names], axis=0)
    five = five[~five.index.duplicated(keep="first")].sort_index()
    # put every 5-min slot of the year on a regular index so absent rows count as missing
    full = pd.date_range(f"{year}-01-01 00:00", f"{year}-12-31 23:55", freq="5min")
    five = five.reindex(full)
    five = five.where(five >= 0)                       # negative = invalid
    mm = five * 25.4
    # hour-ending label: interval [t, t+5) belongs to hour ending ceil((t+5min)/1h)
    hour_end = (mm.index + pd.Timedelta(minutes=5)).ceil("h")
    hourly = mm.groupby(hour_end).sum(min_count=1)
    n5 = mm.notna().groupby(hour_end).sum()
    ds = xr.Dataset(
        {"precip": (("time", "sensor"), hourly.values.astype("float32"),
                    {"units": "mm", "long_name": "hour-ending accumulation (UTC)"}),
         "n5": (("time", "sensor"), n5.values.astype("int8"),
                {"long_name": "number of valid 5-min values in hour"})},
        coords={"time": hourly.index.values, "sensor": hourly.columns.astype(str).values},
    )
    OUT.mkdir(parents=True, exist_ok=True)
    ds.to_netcdf(out, encoding={"precip": {"zlib": True}, "n5": {"zlib": True}})
    print(f"{year}: {five.shape[1]} sensors, {time.time() - t0:.0f}s", flush=True)


if __name__ == "__main__":
    for y in sys.argv[1:]:
        convert(int(y))
