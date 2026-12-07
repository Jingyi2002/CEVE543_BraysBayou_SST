"""Build HCFCD rain-gauge metadata (location, distance to basin, inside-basin flag)."""
import geopandas as gpd
import pandas as pd
import xarray as xr

import config as C

loc = pd.read_excel(C.GAUGES / "RainAndStreamGageLocations.xlsx", engine="calamine")
rain = loc[loc["Sensor Type"].str.contains("Rain", case=False)].copy()
rain["sensor"] = rain["Site_Id"].astype(str) + "_" + rain["sensor_id"].astype(str)
ds = xr.open_dataset(C.PROC / "gauges" / "hcfcd_hourly_2017.nc")
cols = set(ds.sensor.values)
print("rain sensors in location file:", len(rain), " matched to data columns:", rain.sensor.isin(cols).sum(),
      " data columns without location:", len(cols - set(rain.sensor)))
basin = gpd.read_file(C.BASIN).to_crs(32615)
g = gpd.GeoDataFrame(rain, geometry=gpd.points_from_xy(rain.lng, rain.lat), crs=4326).to_crs(32615)
g["in_basin"] = g.within(basin.geometry.iloc[0])
g["dist_basin_km"] = g.distance(basin.geometry.iloc[0]) / 1000
g["dist_centroid_km"] = g.distance(basin.geometry.iloc[0].centroid) / 1000
out = pd.DataFrame(g.drop(columns="geometry"))
out = out.rename(columns={"lng": "lon"})
out.to_csv(C.INTER / "hcfcd_rain_gauges_all.csv", index=False)
print(out[out.dist_basin_km < 5].sort_values("dist_centroid_km")[["sensor", "Location", "lat", "lon", "in_basin", "dist_basin_km"]].to_string())
