"""Build continuous hourly HCFCD gauge series (2002-2024) and screen gauge-years.

HCFCD ALERT gauges transmit on each bucket tip and send a heartbeat every 4 h, so a blank
5-min value means "no report" (dry), not missing. An outage is defined as a gap of more
than the threshold below between consecutive reports; hours inside an outage are set to NaN.

The heartbeat interval changed from ~12 h (before mid-2015) to 4 h, so the outage threshold
is set per sensor-month as max(6 h, 2 x heartbeat + 1 h), where the heartbeat is the median report
spacing in that month, capped at 12 h and set to 12 h when the month has < 20 gaps.

A gauge-year is VALID if
  (1) >= 95 % of its hours are covered, and
  (2) the gauge has no outage hour during any documented major storm in that year.

Outputs
  data/processed/gauges/hcfcd_hourly_2002_2024.nc   precip(time, sensor) with NaN outages
  tables/intermediate/gauge_year_screening.csv                    coverage + validity per sensor-year
"""
import numpy as np
import pandas as pd
import xarray as xr

import config as C

MAX_GAP_H = 6          # minimum outage threshold (h); actual threshold = max(6, 2*heartbeat+1)
HB_MAX = 12            # longest heartbeat interval in the HCFCD protocol (h)
MIN_GAPS = 20          # minimum report gaps in a month to estimate its heartbeat
# Documented high-impact rainfall events in Houston (UTC windows, generous margins)
MAJOR_STORMS = {
    "June 2006 flood": ("2006-06-18", "2006-06-21"),
    "Hurricane Ike": ("2008-09-12", "2008-09-15"),
    "April 2009 flood": ("2009-04-17", "2009-04-20"),
    "Memorial Day 2015": ("2015-05-25", "2015-05-27"),
    "Tax Day 2016": ("2016-04-17", "2016-04-19"),
    "May 2016 flood": ("2016-05-26", "2016-05-28"),
    "Hurricane Harvey": ("2017-08-25", "2017-09-01"),
    "TS Imelda": ("2019-09-18", "2019-09-21"),
    "Hurricane Beryl": ("2024-07-07", "2024-07-09"),
}

parts = [xr.open_dataset(C.PROC / "gauges" / f"hcfcd_hourly_{y}.nc") for y in C.YEARS]
ds = xr.concat(parts, dim="time", join="outer")
ds = ds.sortby("time")
full_t = pd.date_range(ds.time.values[0], ds.time.values[-1], freq="h")
ds = ds.reindex(time=full_t)
reported = (ds.n5.fillna(0) > 0).values            # (time, sensor)
precip = ds.precip.fillna(0).values.astype("float32")

nt, ns = reported.shape
covered = np.zeros_like(reported)
month_id = (full_t.year * 12 + full_t.month).values
hb_rows = []
for s in range(ns):
    r = np.where(reported[:, s])[0]
    if len(r) < 2:
        continue
    covered[r, s] = True
    gaps = np.diff(r)
    # heartbeat interval: median report spacing in the month (12 h before mid-2015, 4 h after)
    gm = month_id[r[:-1]]
    grp = pd.Series(gaps).groupby(gm)
    med, cnt = grp.median(), grp.size()
    # The protocol heartbeat is 12 h (to 2015) or 4 h (from 2016). A month with few reports
    # cannot estimate it (a single long outage would become the "normal" spacing), so months with
    # < MIN_GAPS gaps default to HB_MAX, and the estimate is capped at HB_MAX.
    med = med.where(cnt >= MIN_GAPS, HB_MAX).clip(upper=HB_MAX)
    hb = med.reindex(gm).values
    thresh = np.maximum(MAX_GAP_H, 2 * hb + 1)          # never more than 25 h
    ok = gaps <= thresh
    hb_rows.append(pd.DataFrame({"sensor": ds.sensor.values[s], "month": med.index, "heartbeat_h": med.values}))
    # mark hours between consecutive reports that are close enough
    for a, b in zip(r[:-1][ok], r[1:][ok]):
        covered[a + 1:b, s] = True
precip[~covered] = np.nan
hb = pd.concat(hb_rows)
hb["year"] = hb.month // 12 - (hb.month % 12 == 0)
hb.groupby("year").heartbeat_h.median().to_csv(C.INTER / "hcfcd_heartbeat_by_year.csv")

out = xr.Dataset({"precip": (("time", "sensor"), precip,
                             {"units": "mm", "long_name": "hour-ending accumulation (UTC); NaN = outage"})},
                 coords={"time": full_t, "sensor": ds.sensor.values})
out.to_netcdf(C.PROC / "gauges" / "hcfcd_hourly_2002_2024.nc", encoding={"precip": {"zlib": True}})

cov = pd.DataFrame(covered, index=full_t, columns=ds.sensor.values)
yr = (cov.index - pd.Timedelta(minutes=1)).year            # hour ending 00:00 Jan 1 -> previous year
rows = []
for y in C.YEARS:
    cy = cov[yr == y]
    frac = cy.mean()
    storm_ok = pd.Series(True, index=cov.columns)
    storms_in_year = []
    for name, (a, b) in MAJOR_STORMS.items():
        if pd.Timestamp(a).year == y:
            storms_in_year.append(name)
            storm_ok &= cov.loc[a:b].all()
    for s in cov.columns:
        rows.append({"sensor": s, "year": y, "coverage": round(float(frac[s]), 4),
                     "storm_ok": bool(storm_ok[s]),
                     "valid": bool(frac[s] >= C.COMPLETENESS and storm_ok[s]),
                     "storms": ";".join(storms_in_year)})
scr = pd.DataFrame(rows)
scr.to_csv(C.INTER / "gauge_year_screening.csv", index=False)
nvalid = scr.groupby("sensor").valid.sum()
print("sensors with >=15 valid years:", int((nvalid >= 15).sum()), " >=20:", int((nvalid >= 20).sum()))
