"""Paper Figure 6 and the Harvey numbers in Section 4.3 (experiment E2: Harvey removed).

Uses
  * tables/intermediate/rainyday_returnlevels.csv   base vs noharvey runs (EXCLUDESTORMS, lambda = 458/23)
  * results/rainyday/<scenario>/*_parentstorms.npz   parent catalog storm of every simulated annual max
    (sortrain, parentstorm: 1000 sorted years x 100 realizations, ascending)
  * tables/intermediate/hist_harvey_sensitivity.csv  AORC basin GEV with / without 2017

Outputs
  tables/intermediate/harvey_exclusion.csv  per catalog x duration x T: base, noharvey, % change, 90% widths,
                               share of simulated annual maxima >= the T-yr level whose parent is a Harvey window
  figures/fig6_harvey.(png|pdf)
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import config as C
import plot as S

S.apply()
# catalog storm numbers (file numbers) of the two Harvey windows in each 72-h catalog
# (the D200 72-h catalog is the only one used for E2 in the paper)
HARVEY = {"cat_D200_basin_72h_m460": [460, 412]}
RES = C.RES / "rainyday"

rd = pd.read_csv(C.INTER / "rainyday_returnlevels.csv")
hist = pd.read_csv(C.INTER / "hist_harvey_sensitivity.csv").set_index(["duration_h", "T"])


def harvey_share(cat, d):
    """% of simulated annual maxima at or above each T-yr level whose parent storm is a Harvey window."""
    f = RES / f"{cat}__d{d}" / f"{cat}__d{d}_parentstorms.npz"
    if not f.exists():
        return {}
    p = np.load(f)["parentstorm"]                    # (nyears sorted ascending, nreal)
    ish = np.isin(p, HARVEY[cat])
    n = p.shape[0]
    return {T: 100 * ish[-int(round(n / T)):].mean() for T in C.RETURN_PERIODS}


rows = []
for cat in HARVEY:
    for d in C.DURATIONS:
        share = harvey_share(cat, d)
        for T in C.RETURN_PERIODS:
            b = rd[(rd.catalog == cat) & (rd.variant == "base") & (rd.duration_h == d) & (rd["T"] == T)]
            n = rd[(rd.catalog == cat) & (rd.variant == "noharvey") & (rd.duration_h == d) & (rd["T"] == T)]
            if b.empty:
                continue
            b = b.iloc[0]
            r = {"catalog": cat, "duration_h": d, "T": T, "base_mean": b.depth_mean,
                 "base_w90": b.depth_p95 - b.depth_p05, "harvey_share_pct": share.get(T, np.nan),
                 "gev_23yr": hist.loc[(d, T), "gev_23yr"], "gev_no2017": hist.loc[(d, T), "gev_no2017"]}
            if not n.empty:
                n = n.iloc[0]
                r.update({"noharvey_mean": n.depth_mean, "noharvey_w90": n.depth_p95 - n.depth_p05,
                          "change_pct": 100 * (n.depth_mean / b.depth_mean - 1)})
            rows.append(r)
tab = pd.DataFrame(rows)
tab.to_csv(C.INTER / "harvey_exclusion.csv", index=False)
pd.set_option("display.width", 220)
print(tab[tab["T"].isin([2, 10, 25, 100])].round(1).to_string(index=False))

# ---------------- figure: D200 basin baseline ----------------
cat = "cat_D200_basin_72h_m460"
Ts = C.RETURN_PERIODS
fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.9))

ax = axes[0]
greys = plt.get_cmap("Greys")(np.linspace(0.35, 1.0, len(C.DURATIONS)))
marks = ["o", "s", "^", "v", "D", "o"]
for d, g, m in zip(C.DURATIONS, greys, marks):
    t = tab[(tab.catalog == cat) & (tab.duration_h == d)]
    ax.plot(t["T"], t.harvey_share_pct, color=g, marker=m, ms=3.5, mfc=g if d == 72 else "white", mec=g,
            lw=1.2, label=f"{d} h")
ax.set_ylim(0, 105)
ax.set_ylabel("Simulated annual maxima ≥ T-yr level\nwith Harvey as parent storm (%)")
ax.set_title("(a) How much of the tail is Harvey?", loc="left", fontsize=9)
ax.legend(ncol=2, fontsize=7, loc="upper left", handlelength=1.6, columnspacing=0.8)

for ax, d, lab in [(axes[1], 24, "(b)"), (axes[2], 72, "(c)")]:
    t = tab[(tab.catalog == cat) & (tab.duration_h == d)]
    b = rd[(rd.catalog == cat) & (rd.variant == "base") & (rd.duration_h == d)].sort_values("T")
    n = rd[(rd.catalog == cat) & (rd.variant == "noharvey") & (rd.duration_h == d)].sort_values("T")
    ax.fill_between(b["T"], b.depth_p05, b.depth_p95, color=S.SHADE, lw=0, zorder=1)
    ax.fill_between(n["T"], n.depth_p05, n.depth_p95, facecolor="none", edgecolor=S.SHADE_DARK,
                    hatch="////", lw=0, zorder=1)
    ax.plot(t["T"], t.gev_23yr, color="#7f7f7f", lw=2.2, zorder=2, label="AORC GEV, 23 yr")
    ax.plot(t["T"], t.gev_no2017, color="#7f7f7f", lw=2.2, ls=(0, (2, 1.5)), zorder=2, label="AORC GEV, no 2017")
    ax.plot(b["T"], b.depth_mean, color="black", marker="o", mfc="black", ms=3.5, lw=1.2, zorder=3,
            label="SST D200, all storms")
    ax.plot(n["T"], n.depth_mean, color="black", ls="--", marker="o", mfc="white", ms=3.5, lw=1.2, zorder=3,
            label="SST D200, Harvey removed")
    ax.set_ylabel("Basin-average depth (mm)")
    ax.set_title(f"{lab} {d}-h depth", loc="left", fontsize=9)

for ax in axes:
    ax.set_xscale("log"); ax.set_xticks(Ts); ax.set_xticklabels(Ts); ax.minorticks_off()
    ax.set_xlim(Ts[0] / 1.35, Ts[-1] * 1.35); ax.set_xlabel("Return period (yr)")
    S.academic_axes(ax)
h, l = axes[2].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=4, fontsize=7.5, bbox_to_anchor=(0.5, -0.02))
fig.tight_layout(rect=(0, 0.08, 1, 1), w_pad=1.2)
fig.savefig(C.FIG / "fig6_harvey.png")
fig.savefig(C.FIG / "fig6_harvey.pdf")
print("saved fig6_harvey")
