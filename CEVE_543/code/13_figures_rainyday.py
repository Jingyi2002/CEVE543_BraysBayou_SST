"""Paper Figure 4: basin-average depth-frequency curves from SST (D200 baseline), the 23-year
AORC 3.5-km GEV fit and the 11-year Thiessen gauge GEV fit.

Inputs : tables/intermediate/hist_idf.csv (08), tables/intermediate/rainyday_returnlevels.csv (12)
Output : figures/fig4_basin_idf.(png|pdf)
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import config as C
import plot as S

S.apply()
BASE = "D200"
CAT = f"cat_{BASE}_basin_72h_m460"
hist = pd.read_csv(C.INTER / "hist_idf.csv")
rd = pd.read_csv(C.INTER / "rainyday_returnlevels.csv")
rd = rd[rd.variant == "base"]
Ts = np.array(C.RETURN_PERIODS)


def save(fig, name):
    fig.savefig(C.FIG / f"{name}.png")
    fig.savefig(C.FIG / f"{name}.pdf")
    plt.close(fig)


def hist_curve(source, d, scale="basin"):
    return hist[(hist.source == source) & (hist.duration_h == d) & (hist.scale == scale)].sort_values("T")


def rd_curve(cat, d):
    return rd[(rd.catalog == cat) & (rd.duration_h == d)].sort_values("T")


def logx(ax):
    ax.set_xscale("log")
    ax.set_xticks(Ts); ax.set_xticklabels(Ts)
    ax.minorticks_off()
    ax.set_xlim(Ts[0] / 1.35, Ts[-1] * 1.35)


def plot_rd(ax, r, label="RainyDay SST"):
    ax.fill_between(r["T"], r.depth_p05, r.depth_p95, color=S.SHADE, lw=0, zorder=1)
    st = S.BW["rainyday"]
    ax.plot(r["T"], r.depth_mean, color="black", ls=st["ls"], marker=st["marker"], mfc=st["mfc"],
            mec="black", ms=4, lw=1.5, zorder=4, label=label)


def plot_hist(ax, h, key, label, xfac, ci=True):
    st = S.BW[key]
    x = h["T"].values * xfac
    if ci:
        ax.errorbar(x, h.depth_gev, yerr=[h.depth_gev - h.gev_p05, h.gev_p95 - h.depth_gev],
                    color="black", ls=st["ls"], marker=st["marker"], mfc=st["mfc"], mec="black", ms=4,
                    lw=1.1, elinewidth=0.6, capsize=2, capthick=0.6, zorder=3, label=label)
    else:
        ax.plot(x, h.depth_gev, color="black", ls=st["ls"], marker=st["marker"], mfc=st["mfc"],
                mec="black", ms=4, lw=1.1, zorder=3, label=label)


# ------------------------------------------------ basin-average IDF comparison
def fig_basin_idf():
    fig, axes = plt.subplots(2, 3, figsize=(7.4, 5.0))
    for ax, d in zip(axes.ravel(), C.DURATIONS):
        r = rd_curve(CAT, d)
        if not r.empty:
            plot_rd(ax, r, f"RainyDay {BASE} (mean; band 5–95% of realizations)")
        plot_hist(ax, hist_curve("aorc_1_30_basin", d), "aorc_1_30",
                  "AORC 3.5 km, 23 yr (GEV; bars 5–95% bootstrap)", 0.92)
        plot_hist(ax, hist_curve("gauge_thiessen", d), "gauge",
                  "HCFCD gauges, Thiessen, 11 yr (GEV; bars 5–95%)", 1.09)
        logx(ax)
        ax.set_title(f"{d}-h", fontsize=9.5)
        S.academic_axes(ax)
    for ax in axes[1]:
        ax.set_xlabel("Return period (yr)")
    for ax in axes[:, 0]:
        ax.set_ylabel("Basin-average depth (mm)")
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=2, fontsize=7.5, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.09, 1, 1))
    save(fig, "fig4_basin_idf")



if __name__ == "__main__":
    fig_basin_idf()
    print("Figure 4 written")
