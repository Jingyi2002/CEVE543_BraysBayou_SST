"""Is Brays Bayou a typical location for uniform transposition?  (final report, task 5)

Uniform SST assumes that every admissible footprint position in the domain has the same
extreme-rainfall climatology as the target. Here the Brays Bayou basin footprint (fractional
1/30-deg weights, exactly as RainyDay uses them) is moved to every admissible anchor and the
footprint-average annual maxima (1-72 h, 2002-2024) are computed at each anchor.

Admissible anchor = RainyDay's `valid_anchor`: the binary footprint lies entirely inside the
domain mask. Annual maxima use hour-ending calendar years (as in idf_utils.annual_maxima);
windows that cross 1 January are included by carrying the last 71 h of the previous year, and
windows containing a missing (QC-removed) hour are not eligible.

Outputs
  results/footprint_ams.nc            ams(year, duration, ay, ax) at every anchor of the 1/30-deg grid
  tables/intermediate/footprint_homogeneity.csv    home vs domain-average climatology for D100/D200/D300
"""
import numpy as np
import pandas as pd
import xarray as xr
from scipy.signal import correlate

import config as C

DUR = C.DURATIONS
TAIL = max(DUR) - 1

w = np.load(C.PROC / "basin_weights_coarse.npy")
ys, xs = np.where(w > 0)
y0, x0 = ys.min(), xs.min()                       # home anchor (upper-left of the trimmed footprint)
K = w[y0:ys.max() + 1, x0:xs.max() + 1]
K = K / K.sum()
B = (K > 0).astype(float)
kh, kw = K.shape
ny, nx = w.shape
ay, ax_ = ny - kh + 1, nx - kw + 1
nz = list(zip(*np.where(K > 0)))
print(f"footprint {kh}x{kw}, {len(nz)} cells; home anchor ({y0}, {x0}); anchor grid {ay}x{ax_}", flush=True)


def footprint_series(P):
    """Footprint-weighted average rainfall at every anchor: (T, ay, ax). NaN if any footprint cell is NaN."""
    A = np.zeros((P.shape[0], ay, ax_), dtype="float32")
    for i, j in nz:
        A += np.float32(K[i, j]) * P[:, i:i + ay, j:j + ax_]
    return A


out = np.full((len(C.YEARS), len(DUR), ay, ax_), np.nan, dtype="float32")
tail = None
for k, yr in enumerate(C.YEARS):
    ds = xr.open_dataset(C.PROC / "aorc30" / f"aorc30_hourly_{yr}.nc")
    A = footprint_series(ds.precip.values.astype("float32"))
    if k == 0:
        lat, lon = ds.latitude.values, ds.longitude.values
    full = A if tail is None else np.concatenate([tail, A])
    off = 0 if tail is None else tail.shape[0]
    miss = np.isnan(full)
    z = np.concatenate([np.zeros((1, ay, ax_)), np.cumsum(np.where(miss, 0.0, full), axis=0, dtype="float64")])
    zc = np.concatenate([np.zeros((1, ay, ax_), int), np.cumsum(miss, axis=0)])
    for j, d in enumerate(DUR):
        # window ending at hour index e (0-based in `full`) covers e-d+1..e; keep windows ending in this year
        e = np.arange(max(off, d - 1), full.shape[0])
        r = z[e + 1] - z[e + 1 - d]
        r[(zc[e + 1] - zc[e + 1 - d]) > 0] = -np.inf
        out[k, j] = r.max(axis=0)
    tail = A[-TAIL:]
    print(yr, "done", flush=True)

out[~np.isfinite(out)] = np.nan
da = xr.DataArray(out, dims=("year", "duration", "ay", "ax"),
                  coords={"year": C.YEARS, "duration": DUR,
                          # coordinates of the footprint CENTRE when anchored at (ay, ax)
                          "lat": ("ay", lat[np.arange(ay) + kh // 2]), "lon": ("ax", lon[np.arange(ax_) + kw // 2])},
                  name="ams", attrs={"units": "mm", "home_anchor": f"{y0},{x0}"})
da.to_netcdf(C.RES / "footprint_ams.nc")

# ---------------------------------------------------------------- homogeneity table
home = da.isel(ay=y0, ax=x0)
rows = []
for D in ("D100", "D200", "D300"):
    M = np.load(C.PROC / f"domainmask_{D}.npy").astype(float)
    valid = correlate(M, B, mode="valid", method="direct") >= B.sum() - 1e-6
    assert valid.shape == (ay, ax_) and valid[y0, x0], "home anchor must be admissible"
    for j, d in enumerate(DUR):
        a = out[:, j][:, valid]                                  # (year, anchors)
        h = out[:, j, y0, x0]
        for excl, yrs in (("all", np.ones(len(C.YEARS), bool)), ("no2017", np.array(C.YEARS) != 2017)):
            am, hm = np.nanmean(a[yrs], axis=0), np.nanmean(h[yrs])
            med_a, med_h = np.nanmedian(a[yrs], axis=0), np.nanmedian(h[yrs])
            rows.append({"domain": D, "duration_h": d, "years": excl, "n_anchors": int(valid.sum()),
                         "home_mean_ams": hm, "domain_mean_ams": am.mean(),
                         "ratio_domain_to_home_mean": am.mean() / hm,
                         "home_percentile_mean": (am < hm).mean() * 100,
                         "ratio_domain_to_home_median": med_a.mean() / med_h,
                         # pooled (anchor x year) quantiles ~ what uniform transposition of the historical
                         # annual maxima would give, vs the home series alone
                         "pooled_q50_over_home_q50": np.nanpercentile(a[yrs], 50) / med_h,
                         "pooled_q90_over_home_q90": np.nanpercentile(a[yrs], 90) / np.nanpercentile(h[yrs], 90),
                         "home_max_ams": np.nanmax(h[yrs]), "domain_p99_of_anchor_max": np.nanpercentile(np.nanmax(a[yrs], 0), 99)})
tab = pd.DataFrame(rows)
tab.to_csv(C.INTER / "footprint_homogeneity.csv", index=False)
print(tab[tab.years == "all"].pivot(index="duration_h", columns="domain",
      values=["ratio_domain_to_home_mean", "home_percentile_mean"]).round(3).to_string())
print(tab[tab.years == "no2017"].pivot(index="duration_h", columns="domain",
      values=["ratio_domain_to_home_mean", "home_percentile_mean"]).round(3).to_string())
