"""Annual-maximum extraction and frequency analysis helpers."""
import numpy as np
import pandas as pd
from lmoments3 import distr

import config as C


def hydro_year(index):
    """Calendar year of an hour-ending timestamp (00:00 Jan 1 belongs to previous year)."""
    return (pd.DatetimeIndex(index) - pd.Timedelta(minutes=1)).year


def annual_maxima(series: pd.Series, durations=C.DURATIONS, years=None) -> pd.DataFrame:
    """Annual maximum d-hour depths from an hourly hour-ending series.

    A window containing any NaN hour is not eligible. Returns DataFrame (year x duration).
    """
    s = series.astype("float64")
    yrs = hydro_year(s.index)
    out = {}
    for d in durations:
        roll = s.rolling(d, min_periods=d).sum()
        out[d] = roll.groupby(yrs).max()
    df = pd.DataFrame(out)
    df.index.name = "year"
    df = df.loc[df.index.isin(C.YEARS)]          # drop partial edge years (e.g. 2001 00:00 hour)
    if years is not None:
        df = df.loc[df.index.intersection(years)]
    return df


def gev_fit(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    return distr.gev.lmom_fit(x)


def gev_quantiles(x, T=C.RETURN_PERIODS):
    p = gev_fit(x)
    return np.array([distr.gev.ppf(1 - 1 / t, **p) for t in T])


def empirical_quantiles(x, T=C.RETURN_PERIODS):
    """Weibull plotting positions; NaN where T exceeds n+1."""
    x = np.sort(np.asarray(x, float)[np.isfinite(x)])
    n = len(x)
    Te = (n + 1) / np.arange(n, 0, -1)          # return periods of sorted values
    out = []
    for t in T:
        out.append(np.interp(np.log(t), np.log(Te), x) if t <= Te[-1] else np.nan)
    return np.array(out)


def bootstrap_gev(x, T=C.RETURN_PERIODS, nboot=1000, seed=0, ci=(5, 95)):
    rng = np.random.default_rng(seed)
    x = np.asarray(x, float)[np.isfinite(x)]
    q = np.full((nboot, len(T)), np.nan)
    for b in range(nboot):
        xb = rng.choice(x, size=len(x), replace=True)
        try:
            q[b] = gev_quantiles(xb, T)
        except Exception:
            pass
    return np.nanpercentile(q, ci[0], axis=0), np.nanpercentile(q, ci[1], axis=0)


def frequency_table(ams: pd.DataFrame, label: dict, nboot=1000) -> pd.DataFrame:
    """Return levels (GEV-LMOM + empirical + bootstrap CI) for each duration column."""
    rows = []
    for d in ams.columns:
        x = ams[d].dropna().values
        if len(x) < 8:
            continue
        g = gev_quantiles(x)
        e = empirical_quantiles(x)
        lo, hi = bootstrap_gev(x, nboot=nboot)
        for i, t in enumerate(C.RETURN_PERIODS):
            rows.append({**label, "duration_h": d, "T": t, "n_years": len(x),
                         "depth_gev": g[i], "depth_emp": e[i], "gev_p05": lo[i], "gev_p95": hi[i],
                         "intensity_gev": g[i] / d})
    return pd.DataFrame(rows)
