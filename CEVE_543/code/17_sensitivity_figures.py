"""Paper Figures 5 and 7.

fig5_sensitivity_heatmap : % change of each SST experiment (E1-E4) relative to the D200 baseline
                           (72-h catalog, m = 460, all storms) at T = 10 and 100 yr
fig7_footprint_hist      : mean 24-h annual-maximum basin-footprint depth at every admissible position,
                           divided by Brays Bayou's (2002-2024 excluding 2017), one histogram per domain
Output table: tables/intermediate/sensitivity_summary.csv (% change for every experiment x duration x T; used for Table 4)
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.colors import LinearSegmentedColormap
from scipy.signal import correlate

import config as C
import plot as S

S.apply()
Ts, Ds = C.RETURN_PERIODS, C.DURATIONS
BASE = ("cat_D200_basin_72h_m460", "base")
EXPTS = [("(a) Smaller domain: D100", "cat_D100_basin_72h_m460", "base"),
         ("(b) Larger domain: D300", "cat_D300_basin_72h_m460", "base"),
         ("(c) Harvey removed", "cat_D200_basin_72h_m460", "noharvey"),
         ("(d) 24-h ranked catalog", "cat_D200_basin_24h_m460", "base"),
         ("(e) Fewer storms: m = 230", "cat_D200_basin_72h_m230", "base"),
         ("(f) More storms: m = 1000", "cat_D200_basin_72h_m1000", "base")]

rd = pd.read_csv(C.INTER / "rainyday_returnlevels.csv")
grid = lambda cat, var: (rd[(rd.catalog == cat) & (rd.variant == var)]
                         .pivot_table(index="duration_h", columns="T", values="depth_mean")
                         .reindex(index=Ds, columns=Ts))
base = grid(*BASE)
rows = []
mats = []
for title, cat, var in EXPTS:
    pct = 100 * (grid(cat, var) / base - 1)
    mats.append(pct)
    for d in Ds:
        for T in Ts:
            rows.append({"experiment": title[4:], "catalog": cat, "variant": var, "duration_h": d, "T": T,
                         "baseline_mm": base.loc[d, T], "pct_change": pct.loc[d, T]})
pd.DataFrame(rows).to_csv(C.INTER / "sensitivity_summary.csv", index=False)

# ---------------- Figure 5: one heatmap, rows = SST choice, columns = duration (journal style) ----------------
from matplotlib.colors import BoundaryNorm
LEV = [-60, -40, -20, -10, -5, 5, 10, 20, 40, 60]
base_cmap = LinearSegmentedColormap.from_list("div", [S.BRICK, "#d98b7e", "#f2f2f2", "#8fa8c4", S.NAVY])
cmap = base_cmap.resampled(len(LEV) + 1)
norm = BoundaryNorm(LEV, cmap.N, extend="both")
ROWLAB = ["E1: domain D100", "E1: domain D300", "E2: Harvey removed", "E3: 24-h ranked catalog", "E4: catalog $m$ = 230", "E4: catalog $m$ = 1000"]
fig, axes = plt.subplots(1, 2, figsize=(7.0, 3.0), sharey=True)
for ax, T, lab in [(axes[0], 10, "(a) $T$ = 10 yr"), (axes[1], 100, "(b) $T$ = 100 yr")]:
    a_ = np.array([m[T].values for m in mats])
    im = ax.pcolormesh(np.arange(len(Ds) + 1), np.arange(len(ROWLAB) + 1), np.ma.masked_invalid(a_),
                       cmap=cmap, norm=norm, edgecolors="white", linewidth=0.8)
    for i, j in zip(*np.where(np.isnan(a_))):
        ax.add_patch(plt.Rectangle((j, i), 1, 1, facecolor="white", edgecolor="#9a9a9a", hatch="////", lw=0))
    # cell values: rounded % change, true minus sign, ink chosen from the cell's luminance
    for i, j in zip(*np.where(~np.isnan(a_))):
        v = a_[i, j]
        s = "0" if round(v) == 0 else f"{v:+.0f}".replace("-", "−")
        r, g, b_, _ = cmap(norm(v))
        ink = "white" if 0.2126 * r + 0.7152 * g + 0.0722 * b_ < 0.5 else "#1a1a1a"
        ax.text(j + 0.5, i + 0.5, s, ha="center", va="center", fontsize=6.5, color=ink)
    for y in (2, 3):
        ax.axhline(y, color="black", lw=0.8)
    ax.set_xticks(np.arange(len(Ds)) + 0.5); ax.set_xticklabels(Ds)
    ax.set_yticks(np.arange(len(ROWLAB)) + 0.5); ax.set_yticklabels(ROWLAB)
    ax.set_xlim(0, len(Ds)); ax.set_ylim(len(ROWLAB), 0)
    ax.tick_params(direction="out", length=2.5, top=False, right=False)
    for sp in ax.spines.values():
        sp.set_linewidth(0.7)
    ax.set_xlabel("Duration (h)")
    ax.set_title(lab, loc="left", fontsize=9)
axes[1].tick_params(axis="y", length=0)
fig.tight_layout(rect=(0, 0, 0.9, 1), w_pad=0.8)
cax = fig.add_axes([0.915, 0.22, 0.018, 0.66])
cb = fig.colorbar(im, cax=cax, ticks=LEV, extend="both", spacing="uniform")
cb.set_label("Change relative to baseline (%)", fontsize=8)
cb.ax.tick_params(labelsize=7.5, length=2)
fig.savefig(C.FIG / "fig5_sensitivity_heatmap.png"); fig.savefig(C.FIG / "fig5_sensitivity_heatmap.pdf")
plt.close(fig)

# ---------------- Figure 7: where does Brays sit? ----------------
fp = xr.open_dataset(C.RES / "footprint_ams.nc")
w = np.load(C.PROC / "basin_weights_coarse.npy")
ys, xs = np.where(w > 0)
y0, x0 = ys.min(), xs.min()
B = (w[y0:ys.max() + 1, x0:xs.max() + 1] > 0).astype(float)
valid = {D: correlate(np.load(C.PROC / f"domainmask_{D}.npy").astype(float), B, mode="valid", method="direct")
         >= B.sum() - 1e-6 for D in ("D100", "D200", "D300")}
d = 24
clim = fp.ams.sel(duration=d).sel(year=[y for y in fp.year.values if y != 2017]).mean("year").values
home = clim[y0, x0]

# Figure 7: one histogram per domain - how wet is a random transposition position compared with Brays?
names = ["D100", "D200", "D300"]
data = {D: clim[valid[D]] / home for D in names}
bins = np.arange(0.6, 1.26, 0.025)
fig, axes = plt.subplots(3, 1, figsize=(5.4, 4.8), sharex=True, sharey=True)
for ax, D in zip(axes, names):
    r = data[D]
    n, edges = np.histogram(r, bins=bins)
    pct = 100 * n / n.sum()
    ctr = (edges[:-1] + edges[1:]) / 2
    ax.bar(ctr, pct, width=np.diff(edges), color=np.where(ctr < 1, S.NAVY, "#c9c9c9"),
           edgecolor="white", lw=0.5, align="center")
    ax.axvline(1, color=S.BRICK, lw=1.6)
    ax.axvline(r.mean(), color="black", lw=1, ls="--")
    ax.text(0.015, 0.88, f"{D}  ({r.size} positions)", transform=ax.transAxes, fontsize=8.5, weight="bold", va="top")
    S.academic_axes(ax)
    ax.set_ylabel("Positions (%)")
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
axes[0].legend(handles=[Patch(color=S.NAVY, label="Positions drier than Brays"),
                        Patch(color="#c9c9c9", label="Positions wetter than Brays"),
                        Line2D([], [], color=S.BRICK, lw=1.6, label="Brays Bayou itself (= 1)"),
                        Line2D([], [], color="black", lw=1, ls="--", label="Average of all positions")],
               loc="upper right", fontsize=7, frameon=True, framealpha=1, edgecolor="#bdbdbd")
axes[-1].set_xlabel(f"Mean {d}-h annual maximum at a position, relative to Brays Bayou (2002–2024 excl. 2017)\n"
                    "← drier than Brays                                                    wetter than Brays →")
axes[-1].set_xlim(bins[0], bins[-1])
fig.tight_layout(h_pad=0.4)
fig.savefig(C.FIG / "fig7_footprint_hist.png"); fig.savefig(C.FIG / "fig7_footprint_hist.pdf")
plt.close(fig)

print("saved fig5_sensitivity_heatmap, fig7_footprint_hist")
