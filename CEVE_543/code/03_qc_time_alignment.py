"""Verify the hourly time alignment between HCFCD gauges (hour-ending UTC, see 02) and
AORC v1.1 (Zarr time coordinate). For in-basin gauges, correlate gauge hourly rainfall
with the collocated native AORC cell at lags -3..+3 h during wet hours of the given years.

A peak at lag L means AORC(t + L) best matches gauge(t); AORC timestamps should then be
shifted by -L hours to become hour-ending UTC.

Output: tables/intermediate/qc_time_alignment_*.csv, tables/intermediate/aorc_time_offset_hours.txt (used by 04 and 06)
Usage: python 03_qc_time_alignment.py 2016 2017
"""
import sys

import numpy as np
import pandas as pd
import xarray as xr

import config as C

years = [int(y) for y in sys.argv[1:]] or [2017]
meta = pd.read_csv(C.INTER / "hcfcd_rain_gauges_all.csv")
gauges = meta[meta.in_basin | (meta.sensor == "420_420")]

rows = []
for year in years:
    # read each monthly file once and pull all gauge cells together
    pts, tt = [], []
    for f in sorted((C.RAW / "aorc_native" / str(year)).glob("*.nc")):
        d = xr.open_dataset(f)
        iy = np.abs(d.latitude.values[None, :] - gauges.lat.values[:, None]).argmin(1)
        ix = np.abs(d.longitude.values[None, :] - gauges.lon.values[:, None]).argmin(1)
        pts.append(d["APCP_surface"].values[:, iy, ix])
        tt.append(d.time.values)
    a = pd.DataFrame(np.concatenate(pts), index=np.concatenate(tt), columns=gauges.sensor.values)
    g = xr.open_dataset(C.PROC / "gauges" / f"hcfcd_hourly_{year}.nc")
    for _, r in gauges.iterrows():
        if r.sensor not in g.sensor:
            continue
        gs = g.precip.sel(sensor=r.sensor).fillna(0).to_series()
        if gs.sum() < 100:
            continue
        cell = a[r.sensor]
        for lag in range(-3, 4):
            shifted = cell.copy()
            shifted.index = shifted.index - pd.Timedelta(hours=lag)   # AORC(t+lag) aligned to t
            j = pd.concat([gs, shifted], axis=1, join="inner").dropna()
            j = j[(j.iloc[:, 0] > 0) | (j.iloc[:, 1] > 0)]
            rows.append({"year": year, "sensor": r.sensor, "lag_h": lag,
                         "corr": j.corr().iloc[0, 1], "n": len(j)})

df = pd.DataFrame(rows)
summ = df.groupby("lag_h")["corr"].agg(["mean", "median", "count"])
print(summ)
best = df.loc[df.groupby(["year", "sensor"])["corr"].idxmax()]
print("best-lag counts:\n", best.lag_h.value_counts())
df.to_csv(C.INTER / "qc_time_alignment_lagcorr.csv", index=False)
summ.to_csv(C.INTER / "qc_time_alignment_summary.csv")
# AORC timestamps are shifted by -L hours (L = lag of the highest mean correlation) to become
# hour-ending UTC; 04 and 06 read this offset. For 2016-2017 the peak is at L = 0.
best_lag = int(summ["mean"].idxmax())
(C.INTER / "aorc_time_offset_hours.txt").write_text(f"{-best_lag}\n")
print("AORC -> hour-ending UTC offset (h):", -best_lag)
