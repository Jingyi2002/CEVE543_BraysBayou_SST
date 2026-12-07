"""Extract hourly AORC series (hour-ending UTC) needed for the historical comparisons:

  * native 1/120-deg cell containing each HCFCD rain gauge
  * 1/30-deg cell containing each HCFCD rain gauge
  * basin-average rainfall at both resolutions, using exact cell-area fractions

Output: data/processed/series/aorc_series.nc with variables
  native_pt(time, sensor), coarse_pt(time, sensor), native_basin(time), coarse_basin(time)
"""
import geopandas as gpd
import numpy as np
import pandas as pd
import xarray as xr
from shapely.geometry import box

import config as C
from aorc_qc import qc_hours

OFFSET = int(open(C.INTER / "aorc_time_offset_hours.txt").read().strip())
meta = pd.read_csv(C.INTER / "hcfcd_rain_gauges_all.csv")
basin = gpd.read_file(C.BASIN).to_crs(32615).geometry.iloc[0]
basin_ll = gpd.read_file(C.BASIN).geometry.iloc[0]


def cell_weights(lat, lon, res):
    """Fraction of each grid cell's area inside the basin, normalised to sum to 1."""
    w = np.zeros((len(lat), len(lon)))
    minx, miny, maxx, maxy = basin_ll.bounds
    iy = np.where((lat > miny - res) & (lat < maxy + res))[0]
    ix = np.where((lon > minx - res) & (lon < maxx + res))[0]
    for i in iy:
        for j in ix:
            cell = gpd.GeoSeries([box(lon[j] - res / 2, lat[i] - res / 2,
                                      lon[j] + res / 2, lat[i] + res / 2)], crs=4326).to_crs(32615).iloc[0]
            w[i, j] = cell.intersection(basin).area
    return w / w.sum()


def basin_mean(v, w):
    """Area-weighted basin mean per hour; NaN if any cell with weight > 0 is missing."""
    m = w > 0
    vals = v[:, m]
    out = vals @ w[m]
    out[np.isnan(vals).any(axis=1)] = np.nan
    return out


def nearest_idx(grid, vals):
    return np.abs(grid[None, :] - np.asarray(vals)[:, None]).argmin(axis=1)


inbox = meta[(meta.lat > 27.8) & (meta.lat < 31.6) & (meta.lon > -97.77) & (meta.lon < -93.34)]
sensors = inbox.sensor.values

nat_pt, nat_b, co_pt, co_b, times, co_t = [], [], [], [], [], []
wn = wc = None
for year in C.YEARS:
    for f in sorted((C.RAW / "aorc_native" / str(year)).glob("aorc_v11_??????.nc")):
        ds = xr.open_dataset(f)
        if wn is None:
            lat, lon = ds.latitude.values, ds.longitude.values
            wn = cell_weights(lat, lon, C.AORC_RES)
            gy, gx = nearest_idx(lat, inbox.lat), nearest_idx(lon, inbox.lon)
            np.save(C.PROC / "basin_weights_native.npy", wn)
        v = ds["APCP_surface"].values.astype("float32")
        qc_hours(v)                                   # same QC as the 1/30-deg data
        nat_pt.append(v[:, gy, gx])
        nat_b.append(basin_mean(v, wn))
        times.append(ds.time.values + np.timedelta64(OFFSET, "h"))
    dc = xr.open_dataset(C.PROC / "aorc30" / f"aorc30_hourly_{year}.nc")
    if wc is None:
        clat, clon = dc.latitude.values, dc.longitude.values
        wc = cell_weights(clat, clon, 1 / 30)
        cy, cx = nearest_idx(clat, inbox.lat), nearest_idx(clon, inbox.lon)
        np.save(C.PROC / "basin_weights_coarse.npy", wc)
    vc = dc["precip"].values
    co_pt.append(vc[:, cy, cx])
    co_b.append(basin_mean(vc, wc))
    co_t.append(dc.time.values)
    print(year, flush=True)

# native monthly files start at the hour ending 2002-01-01 00:00 (belongs to 2001); drop it and
# append the hour ending 2025-01-01 00:00 so both resolutions share the same hour-ending axis
f25 = sorted((C.RAW / "aorc_native" / "2025").glob("aorc_v11_202501*.nc"))[0]
d25 = xr.open_dataset(f25).isel(time=slice(0, 1))
v25 = d25["APCP_surface"].values.astype("float32"); qc_hours(v25)
nat_pt.append(v25[:, gy, gx]); nat_b.append(basin_mean(v25, wn))
times.append(d25.time.values + np.timedelta64(OFFSET, "h"))
time = np.concatenate(times)[1:]
nat_pt = [np.concatenate(nat_pt)[1:]]; nat_b = [np.concatenate(nat_b)[1:]]
assert np.array_equal(time, np.concatenate(co_t)), "native and 1/30-deg time axes differ"
out = xr.Dataset(
    {"native_pt": (("time", "sensor"), np.concatenate(nat_pt).astype("float32")),
     "coarse_pt": (("time", "sensor"), np.concatenate(co_pt).astype("float32")),
     "native_basin": (("time",), np.concatenate(nat_b).astype("float32")),
     "coarse_basin": (("time",), np.concatenate(co_b).astype("float32"))},
    coords={"time": time, "sensor": sensors},
    attrs={"units": "mm per hour (hour-ending UTC)",
           "basin": "NLDI basin of USGS 08075000 clipped at gauge (287 km2)"})
assert np.all(np.diff(out.time.values) == np.timedelta64(1, "h")), "time axis not hourly-continuous"
(C.PROC / "series").mkdir(exist_ok=True)
out.to_netcdf(C.PROC / "series" / "aorc_series.nc",
              encoding={k: {"zlib": True} for k in out.data_vars})
print("cells with weight>0: native", int((wn > 0).sum()), " coarse", int((wc > 0).sum()))
