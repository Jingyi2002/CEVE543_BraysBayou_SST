"""Paper Tables 1-4, written as CSV so that every tabulated number can be traced to its source.

Table 1  SST configurations: domain, ranking duration, catalog size m and lambda = m / n
         (catalog_summary.csv from 12; the Harvey-excluded size is m minus the EXCLUDESTORMS
         list stored in the RainyDay parameter file of that run)
Table 2  basin-average return levels (mm) for d = 1, 24, 72 h and T = 10, 100 yr
           gauges, Thiessen, 11 common years   hist_idf.csv  source = gauge_thiessen          depth_gev
           AORC 3.5 km, same 11 years          hist_idf.csv  source = aorc_1_30_basin_common  depth_gev
           AORC 3.5 km, 23 years               hist_idf.csv  source = aorc_1_30_basin         depth_gev, 90% bootstrap
           SST D200 baseline                   rainyday_returnlevels.csv, mean and 5-95% of 100 realizations
Table 3  100-yr SST depths (mm) and % change from the baseline for every configuration of Table 1
Table 4  minimum and maximum % change across configurations for every duration x return period
         (baseline included as 0 %, so the range always contains 0); within_10pct marks the
         shaded cells (all configurations within +-10 %)

Outputs: tables/table1_configurations.csv, tables/table2_basin_return_levels.csv,
         tables/table3_sensitivity_100yr.csv, tables/table4_change_ranges.csv
"""
import json

import pandas as pd

import config as C

BASE = ("cat_D200_basin_72h_m460", "base")
# configuration name, catalog run, variant, domain, ranking duration (h)
RUNS = [("Baseline", "cat_D200_basin_72h_m460", "base", "D200", 72),
        ("Smaller domain", "cat_D100_basin_72h_m460", "base", "D100", 72),
        ("Larger domain", "cat_D300_basin_72h_m460", "base", "D300", 72),
        ("Harvey excluded", "cat_D200_basin_72h_m460", "noharvey", "D200", 72),
        ("24-h ranked catalog", "cat_D200_basin_24h_m460", "base", "D200", 24),
        ("Smaller catalog", "cat_D200_basin_72h_m230", "base", "D200", 72),
        ("Larger catalog", "cat_D200_basin_72h_m1000", "base", "D200", 72)]

hist = pd.read_csv(C.INTER / "hist_idf.csv")
hist = hist[hist.scale == "basin"].set_index(["source", "duration_h", "T"])
rd = pd.read_csv(C.INTER / "rainyday_returnlevels.csv").set_index(["catalog", "variant", "duration_h", "T"])
cs = pd.read_csv(C.INTER / "catalog_summary.csv").set_index("catalog")

# ---------------- Table 1 ----------------
rows = []
for name, cat, var, dom, rank in RUNS:
    n, m = int(cs.loc[cat, "n_years"]), int(cs.loc[cat, "n_storms"])
    if var == "noharvey":
        p = json.loads((C.RES / "rainyday" / f"{cat}__d72_noharvey" / f"{cat}__d72_noharvey.json").read_text())
        m -= len(p["EXCLUDESTORMS"])
    rows.append({"configuration": name, "domain": dom, "ranking_duration_h": rank, "catalog_size": m,
                 "n_years": n, "lambda_per_yr": round(m / n, 2)})
t1 = pd.DataFrame(rows)
t1.to_csv(C.TAB / "table1_configurations.csv", index=False)

# ---------------- Table 2 ----------------
rows = []
for d, T in [(1, 10), (1, 100), (24, 10), (24, 100), (72, 10), (72, 100)]:
    g = hist.loc[("gauge_thiessen", d, T)]
    a11 = hist.loc[("aorc_1_30_basin_common", d, T)]
    a23 = hist.loc[("aorc_1_30_basin", d, T)]
    s = rd.loc[BASE + (d, T)]
    rows.append({"duration_h": d, "T": T, "gauges_11yr": g.depth_gev, "aorc_11yr": a11.depth_gev,
                 "aorc_23yr": a23.depth_gev, "aorc_23yr_p05": a23.gev_p05, "aorc_23yr_p95": a23.gev_p95,
                 "sst_D200": s.depth_mean, "sst_D200_p05": s.depth_p05, "sst_D200_p95": s.depth_p95})
t2 = pd.DataFrame(rows).round(1)
t2.to_csv(C.TAB / "table2_basin_return_levels.csv", index=False)

# ---------------- Table 3 ----------------
rows = []
for name, cat, var, _, _ in RUNS:
    for d in (1, 24, 72):
        key = (cat, var, d, 100)
        if key not in rd.index:
            continue                                   # a 24-h catalog cannot provide 72-h depths
        x, b = rd.loc[key].depth_mean, rd.loc[BASE + (d, 100)].depth_mean
        rows.append({"configuration": name, "duration_h": d, "T": 100,
                     "depth_mm": round(x, 1), "change_pct": round(100 * (x / b - 1), 1)})
t3 = pd.DataFrame(rows)
t3.to_csv(C.TAB / "table3_sensitivity_100yr.csv", index=False)

# ---------------- Table 4 ----------------
chg = []
for name, cat, var, _, _ in RUNS[1:]:
    for d in C.DURATIONS:
        for T in C.RETURN_PERIODS:
            key = (cat, var, d, T)
            if key in rd.index:
                chg.append({"duration_h": d, "T": T, "configuration": name,
                            "pct": 100 * (rd.loc[key].depth_mean / rd.loc[BASE + (d, T)].depth_mean - 1)})
chg = pd.DataFrame(chg)
t4 = chg.groupby(["duration_h", "T"]).pct.agg(min_pct="min", max_pct="max").reset_index()
t4["min_pct"] = t4.min_pct.clip(upper=0).round(1)    # the baseline (0 %) is part of the range
t4["max_pct"] = t4.max_pct.clip(lower=0).round(1)
t4["within_10pct"] = (t4.min_pct >= -10) & (t4.max_pct <= 10)
t4.to_csv(C.TAB / "table4_change_ranges.csv", index=False)

pd.set_option("display.width", 200)
print("Table 1\n", t1.to_string(index=False))
print("\nTable 2\n", t2.to_string(index=False))
print("\nTable 3\n", t3.pivot_table(index="configuration", columns="duration_h", values=["depth_mm", "change_pct"],
                                    sort=False).to_string())
print("\nTable 4\n", t4.pivot_table(index="duration_h", columns="T", values=["min_pct", "max_pct"]).to_string())
print(f"\ncombinations within +-10 %: {int(t4.within_10pct.sum())} of {len(t4)}")
