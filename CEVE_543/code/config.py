"""Shared configuration for the CEVE 543 Brays Bayou SST project."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RAW = DATA / "raw"
PROC = DATA / "processed"
GIS = DATA / "gis"
GAUGES = DATA / "gauges"
FIG = ROOT / "figures"
TAB = ROOT / "tables"                 # paper Tables 1-4
INTER = TAB / "intermediate"          # tables passed between scripts
RES = ROOT / "results"
RAINYDAY_SRC = ROOT.parent / "Source"

# Study period (Stage IV era of AORC, includes Harvey)
YEARS = list(range(2002, 2025))

# Basin: NHDPlus (NLDI) basin of USGS 08075000 clipped at the gauge longitude
BASIN = GIS / "brays_08075000_upstream.geojson"
GAUGE_LAT, GAUGE_LON = 29.69717469, -95.412162
CENTER_LAT, CENTER_LON = 29.6915, -95.5410   # basin centroid

# AORC v1.1 native grid (1/120 deg); indices of the regional download box.
# Box is aligned to 4x4 blocks so that block-averaging gives an exact 1/30 deg grid.
AORC_URL = "https://noaa-nws-aorc-v1-1-1km.s3.amazonaws.com/{year}.zarr"
AORC_RES = 1.0 / 120.0
LAT0_IDX, NLAT = 936, 456     # 27.80 .. 31.59 N
LON0_IDX, NLON = 3868, 532    # -97.77 .. -93.34 E
COARSEN = 4                   # 4x4 native cells -> 1/30 deg (~3.2 km x 3.7 km)

# IDF settings
DURATIONS = [1, 3, 6, 12, 24, 72]
RETURN_PERIODS = [2, 5, 10, 25, 50, 100]
COMPLETENESS = 0.95

for _d in (INTER, FIG, RES):
    _d.mkdir(parents=True, exist_ok=True)
