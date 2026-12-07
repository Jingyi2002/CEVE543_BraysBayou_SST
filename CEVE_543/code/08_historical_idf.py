"""Historical IDF estimates from HCFCD gauges and AORC (native and 1/30 deg).

Comparisons
  point : each screened gauge vs the collocated native AORC cell and 1/30-deg cell,
          using the gauge's valid years only (common valid years)
  areal : AORC basin average (native, 1/30 deg) for all 23 years, and Thiessen-weighted
          gauge areal rainfall vs AORC over the years in which every Thiessen gauge is valid

Outputs: tables/intermediate/hist_ams_*.csv, tables/intermediate/hist_idf.csv, tables/intermediate/thiessen_weights.csv
"""
import geopandas as gpd
import numpy as np
import pandas as pd
import xarray as xr
from shapely.geometry import MultiPoint
from shapely.ops import voronoi_diagram

import config as C
from idf_utils import annual_maxima, frequency_table, hydro_year

MIN_YEARS = 12
meta = pd.read_csv(C.INTER / "hcfcd_rain_gauges_all.csv").set_index("sensor")
scr = pd.read_csv(C.INTER / "gauge_year_screening.csv")
g = xr.open_dataset(C.PROC / "gauges" / "hcfcd_hourly_2002_2024.nc")
a = xr.open_dataset(C.PROC / "series" / "aorc_series.nc")
tg = g.time.to_index()

# --- extra screening: gauge must be covered during the AORC basin annual-max 72-h window ----
basin = a.native_basin.to_series()
r72 = basin.rolling(72).sum()
win = r72.groupby(hydro_year(r72.index)).idxmax()           # end hour of each year's max window
gcov = g.precip.notnull().to_pandas()
for y, tend in win.items():
    seg = gcov.loc[tend - pd.Timedelta(hours=71):tend]
    bad = seg.columns[~seg.all()]
    scr.loc[(scr.year == y) & scr.sensor.isin(bad), "valid"] = False
scr.to_csv(C.INTER / "gauge_year_screening.csv", index=False)

valid_years = scr[scr.valid].groupby("sensor").year.apply(list)

# --- point comparison gauges: inside basin or at the USGS outlet ----------------------------
cands = meta[(meta.in_basin) | (meta.index == "420_420")].index
point_gauges = [s for s in cands if s in valid_years and len(valid_years[s]) >= MIN_YEARS
                and s in a.sensor.values]
print("point gauges:", len(point_gauges))

tables, ams_rows = [], []
for s in point_gauges:
    yrs = valid_years[s]
    lab = {"sensor": s, "name": meta.loc[s, "Location"]}
    for src, ser in [("gauge", g.precip.sel(sensor=s).to_series()),
                     ("aorc_native_cell", a.native_pt.sel(sensor=s).to_series()),
                     ("aorc_1_30_cell", a.coarse_pt.sel(sensor=s).to_series())]:
        ams = annual_maxima(ser, years=yrs)
        tables.append(frequency_table(ams, {**lab, "scale": "point", "source": src}, nboot=300))
        ams_rows.append(ams.assign(sensor=s, source=src).reset_index())
pd.concat(ams_rows).to_csv(C.INTER / "hist_ams_point.csv", index=False)

# --- areal: AORC basin averages, all years -------------------------------------------------
areal_ams = []
for src, var in [("aorc_native_basin", "native_basin"), ("aorc_1_30_basin", "coarse_basin")]:
    ams = annual_maxima(a[var].to_series())
    tables.append(frequency_table(ams, {"sensor": "basin", "name": "Brays Bayou", "scale": "basin",
                                        "source": src}))
    areal_ams.append(ams.assign(source=src).reset_index())

# --- areal: Thiessen gauge network -----------------------------------------------------------
bas = gpd.read_file(C.BASIN).to_crs(32615)
near = meta[(meta.dist_basin_km <= 2.0)]
# Thiessen network: gauges within 2 km of the basin that are valid in every year of the
# 4-h-heartbeat era (2016-2024); this keeps Harvey (2017) and Imelda (2019) in the common record
near = [s for s in near.index if s in valid_years and len(valid_years[s]) >= MIN_YEARS
        and set(range(2016, 2025)) <= set(valid_years[s])]
pts = gpd.GeoSeries(gpd.points_from_xy(meta.loc[near, "lon"], meta.loc[near, "lat"]), crs=4326).to_crs(32615)
vor = voronoi_diagram(MultiPoint(list(pts)), envelope=bas.geometry.iloc[0].buffer(20000))
w = {}
for cellpoly in vor.geoms:
    inter = cellpoly.intersection(bas.geometry.iloc[0]).area
    if inter <= 0:
        continue
    k = int(np.argmin([cellpoly.distance(p) if not cellpoly.contains(p) else 0 for p in pts]))
    w[near[k]] = w.get(near[k], 0) + inter
w = pd.Series(w) / sum(w.values())
w.rename("weight").to_frame().join(meta[["Location", "lat", "lon"]]).to_csv(C.INTER / "thiessen_weights.csv")
common = sorted(set.intersection(*[set(valid_years[s]) for s in w.index]))
print(f"Thiessen gauges: {len(w)}, common valid years: {len(common)} -> {common}")
gw = (g.precip.sel(sensor=list(w.index)).to_pandas() * w.values).sum(axis=1, min_count=len(w))
ams_th = annual_maxima(gw, years=common)
tables.append(frequency_table(ams_th, {"sensor": "basin", "name": "Brays Bayou", "scale": "basin",
                                       "source": "gauge_thiessen"}))
for src, var in [("aorc_native_basin_common", "native_basin"), ("aorc_1_30_basin_common", "coarse_basin")]:
    ams = annual_maxima(a[var].to_series(), years=common)
    tables.append(frequency_table(ams, {"sensor": "basin", "name": "Brays Bayou", "scale": "basin",
                                        "source": src}))
    areal_ams.append(ams.assign(source=src).reset_index())
areal_ams.append(ams_th.assign(source="gauge_thiessen").reset_index())
pd.concat(areal_ams).to_csv(C.INTER / "hist_ams_basin.csv", index=False)

idf = pd.concat(tables, ignore_index=True)
idf.to_csv(C.INTER / "hist_idf.csv", index=False)
print(idf[(idf.scale == "basin") & (idf["T"].isin([10, 100]))]
      .pivot_table(index=["source", "T"], columns="duration_h", values="depth_gev").round(0))
