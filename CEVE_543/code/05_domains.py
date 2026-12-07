"""Build the three candidate transposition domains (D100, D200, D300).

Each domain is a square of side 100/200/300 km centred on the Brays Bayou basin centroid
(UTM 15N), intersected with the set of 1/30-deg cells that have complete AORC coverage
(all 16 native cells valid in every hour; this removes the Gulf, bays and coastal fringe),
and reduced to the 4-connected component containing the basin. Polygons are the union of
those cells, so they follow the coastline at the RainyDay grid resolution.

Outputs: data/gis/domains/D{100,200,300}.shp (EPSG:4326), tables/intermediate/domains.csv
"""
import geopandas as gpd
import numpy as np
import pandas as pd
import xarray as xr
from scipy import ndimage
from shapely.geometry import box
from shapely.ops import unary_union

import config as C

F = C.COARSEN

# --- coarse-grid validity mask from one full year of native data ----------------------
ds = xr.open_mfdataset(sorted((C.RAW / "aorc_native" / "2002").glob("*.nc")))
nat_valid = ds["APCP_surface"].notnull().all("time").values          # (456, 532)
lat, lon = ds.latitude.values, ds.longitude.values
ny, nx = nat_valid.shape
cvalid = nat_valid.reshape(ny // F, F, nx // F, F).all(axis=(1, 3))
clat = lat.reshape(-1, F).mean(axis=1)
clon = lon.reshape(-1, F).mean(axis=1)
dy = dx = 1 / 30
np.save(C.PROC / "aorc30_valid_mask.npy", cvalid)

# --- cell polygons ---------------------------------------------------------------------
LON, LAT = np.meshgrid(clon, clat)
basin = gpd.read_file(C.BASIN)
basin_utm = basin.to_crs(32615)
cx, cy = basin_utm.geometry.iloc[0].centroid.coords[0]
pts = gpd.GeoSeries(gpd.points_from_xy(LON.ravel(), LAT.ravel()), crs=4326).to_crs(32615)
px = pts.x.values.reshape(LON.shape)
py = pts.y.values.reshape(LON.shape)

# cell containing basin centroid (must be valid)
iy = np.argmin(np.abs(clat - C.CENTER_LAT)); ix = np.argmin(np.abs(clon - C.CENTER_LON))

out_dir = C.GIS / "domains"; out_dir.mkdir(parents=True, exist_ok=True)
rows = []
for side in (100, 200, 300):
    h = side * 500.0
    insq = (np.abs(px - cx) <= h) & (np.abs(py - cy) <= h)
    m = insq & cvalid
    lab, _ = ndimage.label(m)                       # 4-connectivity
    m = lab == lab[iy, ix]
    cells = [box(clon[j] - dx / 2, clat[i] - dy / 2, clon[j] + dx / 2, clat[i] + dy / 2)
             for i, j in zip(*np.where(m))]
    poly = unary_union(cells)
    g = gpd.GeoDataFrame({"name": [f"D{side}"], "side_km": [side]}, geometry=[poly], crs=4326)
    g.to_file(out_dir / f"D{side}.shp")
    # RainyDay rasterises with all_touched=True; inset by 0.3 cell so that exactly the
    # intended cells (and not their neighbours) are selected.
    gr = g.copy()
    gr["geometry"] = gr.geometry.buffer(-0.3 * dx, join_style=2)
    gr.to_file(out_dir / f"D{side}_rainyday.shp")
    np.save(C.PROC / f"domainmask_D{side}.npy", m)
    area = g.to_crs(32615).area.iloc[0] / 1e6
    sq_area = side ** 2
    rows.append({"domain": f"D{side}", "side_km": side, "n_cells_1_30deg": int(m.sum()),
                 "area_km2": round(area), "fraction_of_square_on_land": round(area / sq_area, 3),
                 "lon_min": poly.bounds[0], "lat_min": poly.bounds[1],
                 "lon_max": poly.bounds[2], "lat_max": poly.bounds[3]})
df = pd.DataFrame(rows)
df.to_csv(C.INTER / "domains.csv", index=False)
print(df.to_string())
