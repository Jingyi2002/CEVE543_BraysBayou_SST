"""Post-process RainyDay runs.

1. Catalog diagnostics for each catalog run (cat_*/StormCatalog):
   storm dates, ranking depth, transposition-footprint location, meteorological-event id
   (windows separated by < 48 h belong to one event), documented-storm tags (e.g. Harvey),
   annual counts and their dispersion index (var/mean; Poisson = 1).
2. Return levels from every RainyDay scenario (FreqAnalysis CSV with all realizations):
   realization mean and 5-95 % spread at the report return periods.

Outputs: tables/intermediate/catalog_<cat>.csv, tables/intermediate/catalog_summary.csv, tables/intermediate/rainyday_returnlevels.csv
"""
import glob
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

import config as C

MAIN = C.RES / "rainyday"
NAMED = {"Hurricane Harvey": ("2017-08-24", "2017-09-02"), "TS Imelda": ("2019-09-17", "2019-09-21"),
         "Tax Day 2016": ("2016-04-16", "2016-04-20"), "Memorial Day 2015": ("2015-05-23", "2015-05-28"),
         "Hurricane Ike": ("2008-09-12", "2008-09-15"), "TS Allison": ("2001-06-05", "2001-06-12"),
         "Hurricane Beryl": ("2024-07-07", "2024-07-10"), "TS Bill": ("2015-06-15", "2015-06-19"),
         "October 2006 flood": ("2006-10-15", "2006-10-17"), "April 2009 flood": ("2009-04-17", "2009-04-20")}


def catalog_table(cat):
    files = sorted(glob.glob(str(MAIN / cat / "StormCatalog" / "*.nc")))
    ds = xr.open_dataset(files[0])
    lat, lon = ds.latitude.values, ds.longitude.values
    cattime = ds.cattime.values
    df = pd.DataFrame({"start": cattime[:, 0], "end": cattime[:, -1],
                       "depth_mm": ds.basinrainfall.values,
                       "ix": ds.xlocation.values, "iy": ds.ylocation.values})
    gm = ds.gridmask.values > 0
    gy, gx = np.where(gm)
    h, w = gy.max() - gy.min() + 1, gx.max() - gx.min() + 1
    # centre of the footprint at the catalogued location (RainyDay indices = upper-left of trimmed mask)
    df["lat"] = lat[np.clip(df.iy + h // 2, 0, len(lat) - 1)]
    df["lon"] = lon[np.clip(df.ix + w // 2, 0, len(lon) - 1)]
    df = df.sort_values("start").reset_index(drop=True)
    gap = (df.start - df.end.shift()).dt.total_seconds() / 3600
    df["event_id"] = (gap.isna() | (gap >= 48)).cumsum()
    df["named_storm"] = ""
    for name, (a, b) in NAMED.items():
        hit = (df.end >= pd.Timestamp(a)) & (df.start <= pd.Timestamp(b))
        df.loc[hit, "named_storm"] = name
    df["year"] = (df.end - pd.Timedelta(minutes=1)).dt.year
    df["rank"] = df.depth_mm.rank(ascending=False).astype(int)
    return df.sort_values("rank")


def freq_table(scen):
    f = glob.glob(str(MAIN / scen / "*_FreqAnalysis.csv"))
    if not f:
        return None
    try:
        d = pd.read_csv(f[0], skipinitialspace=True)
    except pd.errors.EmptyDataError:          # run still in progress
        return None
    if d.empty:
        return None
    d.columns = [c.strip() for c in d.columns]
    rl = d.filter(like="rlz")
    p = json.loads((MAIN / scen / f"{scen}.json").read_text())
    # variant = whatever follows "__d<dur>" in the scenario name ("" -> base), e.g. "noharvey"
    variant = re.sub(r"^d\d+_?", "", scen.split("__")[1]) if "__" in scen else ""
    excl = p.get("EXCLUDESTORMS", [])
    excl = excl if isinstance(excl, list) else []
    rows = []
    for T in C.RETURN_PERIODS:
        i = int(np.argmin(np.abs(d.returnperiod - T)))
        v = rl.iloc[i].values.astype(float)
        rows.append({"scenario": scen, "catalog": scen.split("__")[0], "duration_h": p["DURATION"], "T": T,
                     "depth_mean": v.mean(), "depth_p05": np.percentile(v, 5),
                     "depth_p95": np.percentile(v, 95), "nreal": len(v), "nyears": p["NYEARS"],
                     "nstorms": p["NSTORMS"], "domain": Path(p["DOMAINSHP"]).stem.replace("_rainyday", ""),
                     "area": p["POINTAREA"], "variant": variant or "base",
                     "n_excluded": len(excl), "lambda_per_yr": (p["NSTORMS"] - len(excl)) / len(p["INCLUDEYEARS"])})
    return rows


if __name__ == "__main__":
    summ = []
    for cdir in sorted(MAIN.glob("cat_*")):
        if "__" in cdir.name or "pilot" in cdir.name or not (cdir / "StormCatalog").exists():
            continue
        t = catalog_table(cdir.name)
        t.to_csv(C.INTER / f"catalog_{cdir.name}.csv", index=False)
        years = json.loads((cdir / f"{cdir.name}.json").read_text())["INCLUDEYEARS"]
        years = list(C.YEARS) if isinstance(years, str) else [int(y) for y in years]
        counts = t.groupby("year").size().reindex(years, fill_value=0)
        ds = xr.open_dataset(sorted(glob.glob(str(cdir / "StormCatalog" / "*.nc")))[0])
        summ.append({"catalog": cdir.name, "n_years": len(years), "n_storms": len(t), "lambda_per_yr": len(t) / len(years),
                     "n_events": t.event_id.nunique(), "domain_cells": int((ds.domainmask > 0).sum()),
                     "annual_count_mean": counts.mean(), "annual_count_var": counts.var(),
                     "dispersion_index": counts.var() / counts.mean(),
                     "years_without_storm": int((counts == 0).sum()),
                     "harvey_windows": int((t.named_storm == "Hurricane Harvey").sum()),
                     "harvey_rank_top": int(t.loc[t.named_storm == "Hurricane Harvey", "rank"].min())
                     if (t.named_storm == "Hurricane Harvey").any() else None,
                     "top_depth_mm": t.depth_mm.max(), "min_depth_mm": t.depth_mm.min(),
                     "frac_jun_nov": t.start.dt.month.isin(range(6, 12)).mean()})
    pd.DataFrame(summ).to_csv(C.INTER / "catalog_summary.csv", index=False)
    print(pd.DataFrame(summ).round(2).to_string())

    rows = []
    for sdir in sorted(MAIN.glob("cat_*")):
        if "pilot" in sdir.name:
            continue
        r = freq_table(sdir.name)
        if r:
            rows += r
    rl = pd.DataFrame(rows)
    rl.to_csv(C.INTER / "rainyday_returnlevels.csv", index=False)
    if len(rl):
        print(rl.pivot_table(index=["catalog", "T"], columns="duration_h", values="depth_mean").round(0))
