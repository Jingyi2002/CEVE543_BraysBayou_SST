"""Download a regional subset of NOAA AORC v1.1 hourly precipitation (native 1/120 deg).

Reads the public AWS Zarr store (s3://noaa-nws-aorc-v1-1-1km) over HTTPS, subsets the
regional box defined in config.py, and writes one compressed NetCDF per month
(int16 packed, 0.1 mm resolution, NaN over ocean / missing).

The first hour of the following year (valid 2025-01-01 00:00, i.e. the last hour of 2024 in the
hour-ending convention) is downloaded separately with --first-hour; 04 and 06 append it.

Usage:  python 01_download_aorc.py 2002 2003 ... 2024
        python 01_download_aorc.py --first-hour 2025
"""
import sys
import time

import numpy as np
import xarray as xr

import config as C

ENC = {"APCP_surface": {"zlib": True, "complevel": 4, "shuffle": True,
                        "dtype": "int16", "scale_factor": 0.1,
                        "_FillValue": np.int16(-32767),
                        "chunksizes": (24, C.NLAT, C.NLON)}}


def download_year(year: int) -> None:
    outdir = C.RAW / "aorc_native" / str(year)
    outdir.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    ds = xr.open_zarr(C.AORC_URL.format(year=year), consolidated=True)
    da = ds["APCP_surface"].isel(
        latitude=slice(C.LAT0_IDX, C.LAT0_IDX + C.NLAT),
        longitude=slice(C.LON0_IDX, C.LON0_IDX + C.NLON),
    )
    for month in range(1, 13):
        out = outdir / f"aorc_v11_{year}{month:02d}.nc"
        if out.exists():
            continue
        sel = da.sel(time=da.time.dt.month == month).astype("float32").load()
        sel = sel.to_dataset(name="APCP_surface")
        sel["APCP_surface"].attrs = {
            "units": "mm", "long_name": "hourly accumulated precipitation",
            "source": "NOAA AORC v1.1 (s3://noaa-nws-aorc-v1-1-1km)",
            "time_convention": "AORC valid time (see 03_qc_time_alignment.py)",
        }
        tmp = out.with_suffix(".tmp")
        sel.to_netcdf(tmp, encoding=ENC)
        tmp.rename(out)
    print(f"{year}: done in {time.time() - t0:.0f}s", flush=True)


def download_first_hour(year: int) -> None:
    outdir = C.RAW / "aorc_native" / str(year)
    outdir.mkdir(parents=True, exist_ok=True)
    out = outdir / f"aorc_v11_{year}010100_firsthour.nc"
    if out.exists():
        return
    ds = xr.open_zarr(C.AORC_URL.format(year=year), consolidated=True)
    sel = ds["APCP_surface"].isel(time=slice(0, 1),
                                  latitude=slice(C.LAT0_IDX, C.LAT0_IDX + C.NLAT),
                                  longitude=slice(C.LON0_IDX, C.LON0_IDX + C.NLON)).astype("float32").load()
    sel.to_dataset(name="APCP_surface").to_netcdf(
        out, encoding={"APCP_surface": {"zlib": True, "complevel": 4, "shuffle": True}})
    print(f"{year}: first hour written", flush=True)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--first-hour"]:
        download_first_hour(int(sys.argv[2]))
    else:
        for y in sys.argv[1:]:
            download_year(int(y))
