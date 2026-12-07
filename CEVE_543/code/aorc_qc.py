"""Quality control for AORC v1.1 hourly precipitation (native 1/120-deg grid).

AORC v1.1 contains corrupted hours in this region (e.g. 2015-03-26 01-05 UTC: hundreds of
negative values and values > 3000 mm/h; 2024-06-10/12: coherent patches up to ~2300 mm/h).
Rules (applied to each hour):
  1. value < -0.5 mm                                  -> flagged
  2. connected patch of cells > 100 mm/h whose peak > 250 mm/h -> whole patch flagged,
     dilated by 2 cells (250 mm/h exceeds Harvey's native AORC maximum, 228 mm/h, and any
     recorded hourly rainfall in Texas)
  3. if > 1 % of valid cells in an hour are flagged   -> whole hour flagged (corrupted hour)
Flagged values become NaN (missing).
"""
import numpy as np
from scipy import ndimage

NEG_TOL = -0.5
PATCH_THRESH = 100.0
PEAK_MAX = 250.0
HOUR_FRAC = 0.01
STRUCT = ndimage.generate_binary_structure(2, 2)


def qc_hours(arr, times=None, log=None):
    """arr: (time, y, x) float32 mm, modified in place. Returns number of flagged values."""
    nflag = 0
    for k in range(arr.shape[0]):
        a = arr[k]
        valid = np.isfinite(a)
        if not valid.any():
            continue
        neg = a < NEG_TOL
        hi = np.nan_to_num(a) > PATCH_THRESH
        bad = neg.copy()
        if np.nanmax(a) > PEAK_MAX:
            lab, n = ndimage.label(hi, structure=STRUCT)
            peaks = ndimage.maximum(np.nan_to_num(a), lab, index=np.arange(1, n + 1))
            badlab = np.where(peaks > PEAK_MAX)[0] + 1
            patch = np.isin(lab, badlab)
            bad |= ndimage.binary_dilation(patch, structure=STRUCT, iterations=2)
        if not bad.any():
            continue
        frac = (bad & valid).sum() / valid.sum()
        whole = frac > HOUR_FRAC
        if whole:
            bad = valid
        nflag += int((bad & valid).sum())
        a[bad] = np.nan
        if log is not None:
            log.append({"time": None if times is None else str(times[k]),
                        "n_flagged": int((bad & valid).sum()), "whole_hour": bool(whole),
                        "frac_flagged": round(float(frac), 5)})
    return nflag
