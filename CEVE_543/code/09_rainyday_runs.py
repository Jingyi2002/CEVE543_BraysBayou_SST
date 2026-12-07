"""Generate RainyDay parameter files and run them sequentially, logging runtime, peak RAM
and disk use for each run (results/rainyday/run_log.csv).

Two kinds of run:
  catalog run  : CREATECATALOG=true, DURATION = ranking duration (e.g. 72 h), FREQANALYSIS=false;
                 afterwards the domain mask and basin footprint are checked against the intended grids.
  duration run : reuses a catalog (symlinked StormCatalog) with a shorter DURATION and
                 DURATIONCORRECTION=true, i.e. the maximum d-hour accumulation inside each
                 transposed catalog window (see note in main()).

Usage examples
  python 09_rainyday_runs.py catalog --domain D200 --area basin --catdur 72 --m 460
  python 09_rainyday_runs.py durations --catalog cat_D200_basin_72h_m460 --durations 1 3 6 12 24
  (add --nyears / --nreal to change the simulation size, e.g. for a pilot)
  python 09_rainyday_runs.py durations --catalog cat_D200_basin_72h_m460 --durations 72 --exclude 460 412 --suffix _noharvey
"""
import argparse
import json
import os
import re
import subprocess
import time
from pathlib import Path

import pandas as pd

import config as C

PY = "/opt/anaconda3/envs/ceve543/bin/python"
MAIN = C.RES / "rainyday"
MAIN.mkdir(parents=True, exist_ok=True)
LOG = MAIN / "run_log.csv"
RETURN_LEVELS = [2, 5, 10, 25, 50, 100, 200, 500]


def base_params(name, domain, area, duration, nstorms, nyears, nreal, create):
    p = {
        "MAINPATH": str(MAIN),
        "SCENARIONAME": name,
        "RAINPATH": str(C.PROC / "rainyday_input" / "*" / "AORC30.*.nc"),
        "CATALOGNAME": name.split("__")[0],
        "CREATECATALOG": "true" if create else "false",
        "DURATION": duration,
        "NYEARS": nyears,
        "NREALIZATIONS": nreal,
        "NSTORMS": nstorms,
        "TIMESEPARATION": 0,                 # 0 -> windows may not overlap (separation = DURATION)
        "DOMAINTYPE": "irregular",
        "DOMAINSHP": str(C.GIS / "domains" / f"{domain}_rainyday.shp"),
        "DIAGNOSTICPLOTS": "false",
        "FREQANALYSIS": "true",
        "SCENARIOS": "false",
        "INCLUDEYEARS": list(C.YEARS),   # explicit list: RainyDay then uses n = len(list) for lambda = m/n
        "EXCLUDEMONTHS": "none",
        "DURATIONCORRECTION": "false",
        "TRANSPOSITION": "uniform",
        "RESAMPLING": "poisson",
        "RETURNLEVELS": RETURN_LEVELS,
        "UNCERTAINTY": "all_realizations",
        "CALCTYPE": "ams",
        "tempscaling": "false",
        "VARIABLES": {"rainname": "precrate", "latname": "latitude", "longname": "longitude"},
    }
    if area == "basin":
        p["POINTAREA"] = "watershed"
        p["WATERSHEDSHP"] = str(C.GIS / "brays_08075000_upstream.shp")
    elif area == "cell":
        # single 1/30-deg cell at the USGS 08075000 / HCFCD 420 gauge
        p["POINTAREA"] = "point"
        p["POINTLAT"] = C.GAUGE_LAT
        p["POINTLON"] = C.GAUGE_LON
    else:
        raise ValueError(area)
    return p


def du_mb(path):
    return sum(f.stat().st_size for f in Path(path).rglob("*") if f.is_file()) / 1e6


def compress_catalog(sdir):
    """Losslessly re-write each catalog storm file with zlib (RainyDay writes them uncompressed)."""
    import xarray as xr
    before = du_mb(sdir / "StormCatalog")
    for f in sorted((sdir / "StormCatalog").glob("*.nc")):
        with xr.open_dataset(f, decode_times=False) as ds:
            ds = ds.load()
        keep = ("dtype", "_FillValue")
        enc = {v: {**{k: ds[v].encoding[k] for k in keep if k in ds[v].encoding},
                   "zlib": True, "complevel": 4} for v in ds.data_vars if ds[v].ndim >= 1}
        tmp = f.with_suffix(".tmp")
        ds.to_netcdf(tmp, encoding=enc)
        tmp.replace(f)
    return before, du_mb(sdir / "StormCatalog")


def run(params, tag):
    sdir = MAIN / params["SCENARIONAME"]
    sdir.mkdir(exist_ok=True)
    pfile = sdir / f"{params['SCENARIONAME']}.json"
    pfile.write_text(json.dumps(params, indent=1))
    logf = sdir / "rainyday_stdout.log"
    t0 = time.time()
    with open(logf, "w") as fh:
        proc = subprocess.run(["/usr/bin/time", "-l", PY, str(C.RAINYDAY_SRC / "RainyDay_Py3.py"), str(pfile)],
                              stdout=fh, stderr=subprocess.STDOUT, cwd=str(C.RAINYDAY_SRC))
    wall = time.time() - t0
    txt = logf.read_text()
    m = re.search(r"(\d+)\s+maximum resident set size", txt)
    peak = int(m.group(1)) / 1e9 if m else float("nan")
    row = {"scenario": params["SCENARIONAME"], "tag": tag, "returncode": proc.returncode,
           "wall_min": round(wall / 60, 2), "peak_rss_GB": round(peak, 2),
           "disk_MB": round(du_mb(sdir), 1), "duration": params["DURATION"],
           "nstorms": params["NSTORMS"], "nyears": params["NYEARS"], "nreal": params["NREALIZATIONS"],
           "time": pd.Timestamp.now().isoformat(timespec="seconds")}
    pd.DataFrame([row]).to_csv(LOG, mode="a", header=not LOG.exists(), index=False)
    print(row, flush=True)
    if proc.returncode != 0 or "Traceback" in txt:
        print(txt[-3000:])
        raise SystemExit(f"RainyDay run {params['SCENARIONAME']} FAILED (returncode {proc.returncode}); "
                         f"see {logf}")
    return row


def check_masks(sdir, domain, area):
    """Stop if RainyDay's domain mask or basin footprint differs from the intended grids."""
    import glob
    import numpy as np
    import xarray as xr
    f = sorted(glob.glob(str(sdir / "StormCatalog" / "*.nc")))[0]
    ds = xr.open_dataset(f)
    g = xr.open_dataset(C.PROC / "aorc30" / "aorc30_hourly_2002.nc")
    iy = np.array([np.argmin(np.abs(g.latitude.values - v)) for v in ds.latitude.values])
    ix = np.array([np.argmin(np.abs(g.longitude.values - v)) for v in ds.longitude.values])
    want = np.load(C.PROC / f"domainmask_{domain}.npy")[np.ix_(iy, ix)]
    got = ds.domainmask.values > 0
    msg = f"domain cells RainyDay {got.sum()} / intended {want.sum()}, mismatched {(got != want).sum()}"
    ok = (got == want).all()
    if area == "basin":
        w = np.load(C.PROC / "basin_weights_coarse.npy")[np.ix_(iy, ix)]
        gm = ds.gridmask.values
        yy, xx = np.indices(gm.shape)
        dy = (yy * gm).sum() / gm.sum() - (yy * w).sum() / w.sum()
        dx = (xx * gm).sum() / gm.sum() - (xx * w).sum() / w.sum()
        msg += f"; basin centroid offset (rows, cols) = ({dy:+.3f}, {dx:+.3f})"
        ok &= abs(dy) < 0.15 and abs(dx) < 0.15
    print("mask check:", msg, flush=True)
    if not ok:
        raise SystemExit(f"mask check FAILED for {sdir.name}: {msg}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["catalog", "durations"])
    ap.add_argument("--domain", default="D200")
    ap.add_argument("--area", default="basin", choices=["basin", "cell"])
    ap.add_argument("--catdur", type=int, default=72)
    ap.add_argument("--m", type=int, default=460)
    ap.add_argument("--catalog")
    ap.add_argument("--durations", type=int, nargs="+", default=[1, 3, 6, 12, 24, 72])
    ap.add_argument("--nyears", type=int, default=1000)
    ap.add_argument("--nreal", type=int, default=100)
    ap.add_argument("--suffix", default="")
    ap.add_argument("--years", type=int, nargs="+", default=None, help="INCLUDEYEARS (default all)")
    ap.add_argument("--exclude", type=int, nargs="+", default=None,
                    help="EXCLUDESTORMS: catalog storm numbers (file numbers) to drop; lambda = (m - k)/n")
    a = ap.parse_args()

    if a.mode == "catalog":
        name = f"cat_{a.domain}_{a.area}_{a.catdur}h_m{a.m}{a.suffix}"
        p = base_params(name, a.domain, a.area, a.catdur, a.m, a.nyears, a.nreal, create=True)
        if a.years:
            p["INCLUDEYEARS"] = a.years
        # build the catalog only; all durations (incl. the catalog duration) are simulated through
        # the duration path, which also avoids RainyDay's 2-D/3-D mismatch in point mode
        p["FREQANALYSIS"] = "false"
        row = run(p, "catalog")
        check_masks(MAIN / name, a.domain, a.area)
        if row["returncode"] == 0:
            b, a2 = compress_catalog(MAIN / name)
            print(f"catalog compressed: {b:.0f} MB -> {a2:.0f} MB", flush=True)
            pd.DataFrame([{"scenario": name, "catalog_MB_raw": round(b, 1), "catalog_MB_zlib": round(a2, 1)}]) \
                .to_csv(MAIN / "catalog_sizes.csv", mode="a", header=not (MAIN / "catalog_sizes.csv").exists(), index=False)
    else:
        cat = a.catalog
        cp = json.loads((MAIN / cat / f"{cat}.json").read_text())
        dom = Path(cp["DOMAINSHP"]).stem.replace("_rainyday", "")
        area = "basin" if cp["POINTAREA"] == "watershed" else "cell"
        for d in a.durations:
            name = f"{cat}__d{d}{a.suffix}"
            sdir = MAIN / name
            sdir.mkdir(exist_ok=True)
            link = sdir / "StormCatalog"
            if not link.exists():
                os.symlink(MAIN / cat / "StormCatalog", link)
            p = base_params(name, dom, area, d, cp["NSTORMS"], a.nyears, a.nreal, create=False)
            p["INCLUDEYEARS"] = cp["INCLUDEYEARS"]          # same years -> same n and lambda
            # RainyDay prints that it turns duration correction on when the catalog is longer than
            # DURATION, but never sets the flag and then crashes in a legacy branch
            # (NameError 'temparray', RainyDay_Py3.py ~l.2321). Setting it explicitly selects the
            # intended path: d-hour rolling sums and the max footprint-average d-hour depth of each
            # transposed storm (SSTalt with durcheck=True).
            p["DURATIONCORRECTION"] = "true"
            if a.exclude:
                p["EXCLUDESTORMS"] = a.exclude
            run(p, f"duration_from_{cat}" + (f"_exclude{len(a.exclude)}" if a.exclude else ""))


if __name__ == "__main__":
    main()
