"""Domain diagnostics on the 1/30-deg AORC grid (2002-2024):

  * per-cell annual maxima of 24-h and 72-h rainfall (mean, max) and month of occurrence
  * share of annual maxima in the tropical season (Jun-Nov)
  * gradients with distance from the coast, and homogeneity statistics inside D100/D200/D300

Outputs
  results/domain_diag.nc                 maps (mean_ams24, mean_ams72, max_ams72, frac_tropical24, ...)
  tables/intermediate/domain_homogeneity.csv
"""
import numpy as np
import pandas as pd
import xarray as xr
from scipy import ndimage

import config as C

valid = np.load(C.PROC / "aorc30_valid_mask.npy")
ams24, ams72, mon24, mon72 = [], [], [], []
for y in C.YEARS:
    ds = xr.open_dataset(C.PROC / "aorc30" / f"aorc30_hourly_{y}.nc")
    v = ds.precip.values.astype("float64")
    miss = np.isnan(v)
    z = np.concatenate([np.zeros((1,) + v.shape[1:]), np.cumsum(np.where(miss, 0.0, v), axis=0)])
    zc = np.concatenate([np.zeros((1,) + v.shape[1:], int), np.cumsum(miss, axis=0)])
    months = pd.DatetimeIndex(ds.time.values - np.timedelta64(1, "m")).month.values
    for d, a_list, m_list in [(24, ams24, mon24), (72, ams72, mon72)]:
        r = z[d:] - z[:-d]                                     # window sums (missing treated as 0)
        r[(zc[d:] - zc[:-d]) > 0] = -np.inf                    # ... but only complete windows count
        k = r.argmax(axis=0)
        mx = r.max(axis=0)
        a_list.append(np.where(np.isfinite(mx), mx, np.nan))
        m_list.append(np.where(np.isfinite(mx), months[k + d - 1], 0))
    lat, lon = ds.latitude.values, ds.longitude.values
    print(y, flush=True)

ams24 = np.array(ams24); ams72 = np.array(ams72)
mon24 = np.array(mon24); mon72 = np.array(mon72)
for arr in (ams24, ams72):
    arr[:, ~valid] = np.nan
def trop(m):
    ok = m > 0
    return np.where(ok.any(axis=0), (np.isin(m, [6, 7, 8, 9, 10, 11]) & ok).sum(axis=0) / np.maximum(ok.sum(axis=0), 1), np.nan)

# distance from the nearest invalid (water / no-data) cell, km
ky = 111.0 / 30
kx = 111.0 * np.cos(np.deg2rad(29.7)) / 30
dist = ndimage.distance_transform_edt(valid, sampling=(ky, kx))

out = xr.Dataset(
    {"mean_ams24": (("latitude", "longitude"), np.nanmean(ams24, 0)),
     "mean_ams72": (("latitude", "longitude"), np.nanmean(ams72, 0)),
     "max_ams72": (("latitude", "longitude"), np.nanmax(ams72, 0)),
     "max_ams24": (("latitude", "longitude"), np.nanmax(ams24, 0)),
     "frac_tropical24": (("latitude", "longitude"), np.where(valid, trop(mon24), np.nan)),
     "frac_tropical72": (("latitude", "longitude"), np.where(valid, trop(mon72), np.nan)),
     "dist_coast_km": (("latitude", "longitude"), np.where(valid, dist, np.nan)),
     "ams24": (("year", "latitude", "longitude"), ams24),
     "ams72": (("year", "latitude", "longitude"), ams72),
     "month24": (("year", "latitude", "longitude"), mon24.astype("int8")),
     "month72": (("year", "latitude", "longitude"), mon72.astype("int8"))},
    coords={"latitude": lat, "longitude": lon, "year": C.YEARS})
out.to_netcdf(C.RES / "domain_diag.nc")

# homogeneity inside each domain
rows = []
iy = np.argmin(np.abs(lat - C.CENTER_LAT)); ix = np.argmin(np.abs(lon - C.CENTER_LON))
for dname in ("D100", "D200", "D300"):
    m = np.load(C.PROC / f"domainmask_{dname}.npy")
    for d in (24, 72):
        f = out[f"mean_ams{d}"].values[m]
        rows.append({"domain": dname, "duration_h": d, "n_cells": int(m.sum()),
                     "mean_of_cell_mean_ams_mm": f.mean(), "cv_across_cells": f.std() / f.mean(),
                     "p10_mm": np.percentile(f, 10), "p90_mm": np.percentile(f, 90),
                     "ratio_p90_p10": np.percentile(f, 90) / np.percentile(f, 10),
                     "corr_with_dist_coast": np.corrcoef(f, out.dist_coast_km.values[m])[0, 1],
                     "frac_ams_tropical_season": np.nanmean(out[f"frac_tropical{d}"].values[m]),
                     "max_ams_mm": np.nanmax(out[f"max_ams{d}"].values[m])})
df = pd.DataFrame(rows)
df.to_csv(C.INTER / "domain_homogeneity.csv", index=False)
print(df.round(3).to_string())
