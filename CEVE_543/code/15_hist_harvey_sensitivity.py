"""Historical AORC basin IDF with and without 2017 (Harvey) and comparison with SST (task 5).

For the 23-year AORC 1/30-deg basin annual maxima:
  * GEV-LMOM return levels with all years and with 2017 removed (22 years)
  * empirical (Weibull) return levels, all years
  * Harvey's rank in each duration's AMS
and the relative difference of the D200 SST baseline from each of these.

Output: tables/intermediate/hist_harvey_sensitivity.csv
"""
import numpy as np
import pandas as pd

import config as C
from idf_utils import empirical_quantiles, gev_fit, gev_quantiles

ams = pd.read_csv(C.INTER / "hist_ams_basin.csv")
ams = ams[ams.source == "aorc_1_30_basin"].set_index("year")
rd = pd.read_csv(C.INTER / "rainyday_returnlevels.csv")
if "variant" in rd:
    rd = rd[rd.variant == "base"]
sst = rd[rd.catalog == "cat_D200_basin_72h_m460"].set_index(["duration_h", "T"]).depth_mean

rows = []
for d in C.DURATIONS:
    x = ams[str(d)]
    x22 = x.drop(2017)
    g23, g22, e23 = gev_quantiles(x.values), gev_quantiles(x22.values), empirical_quantiles(x.values)
    k23, k22 = gev_fit(x.values)["c"], gev_fit(x22.values)["c"]
    rank = int(x.rank(ascending=False)[2017])
    for i, T in enumerate(C.RETURN_PERIODS):
        s = sst.get((d, T), np.nan)
        rows.append({"duration_h": d, "T": T, "gev_23yr": g23[i], "gev_no2017": g22[i], "emp_23yr": e23[i],
                     "harvey_ams_mm": x[2017], "harvey_rank": rank, "second_largest_mm": x.nlargest(2).iloc[-1],
                     "gev_shape_23yr": k23, "gev_shape_no2017": k22,
                     "sst_D200": s,
                     "sst_vs_gev23_pct": 100 * (s / g23[i] - 1), "sst_vs_gevno2017_pct": 100 * (s / g22[i] - 1),
                     "sst_vs_emp23_pct": 100 * (s / e23[i] - 1)})
out = pd.DataFrame(rows)
out.to_csv(C.INTER / "hist_harvey_sensitivity.csv", index=False)
pd.set_option("display.width", 200)
print(out[["duration_h", "T", "gev_23yr", "gev_no2017", "emp_23yr", "sst_D200",
           "sst_vs_gev23_pct", "sst_vs_gevno2017_pct", "sst_vs_emp23_pct"]].round(1).to_string(index=False))
print(out.groupby("duration_h")[["harvey_ams_mm", "harvey_rank", "second_largest_mm",
                                 "gev_shape_23yr", "gev_shape_no2017"]].first().round(3))
