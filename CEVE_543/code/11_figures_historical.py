"""Paper Figures 1-3 (study area, coastal gradient, point-scale AORC/gauge ratios).

fig1_study_area       Figure 1: (a) domains + mean 24-h AMS field, (b) basin, gauges, 3.5-km grid
fig2_coast_gradient   Figure 2: mean 72-h AMS vs distance from the coast, by domain
fig3_point_ratios     Figure 3: AORC / gauge return-level ratios at the 11 point gauges

Table written: tables/intermediate/point_ratio_median.csv (median ratios plotted in Figure 3)
"""
import cartopy.crs as ccrs
import cartopy.feature as cfeature
import geopandas as gpd
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.lines import Line2D
from shapely.geometry import box

import config as C
import plot as S

S.apply()
C.FIG.mkdir(exist_ok=True)
PROJ = ccrs.PlateCarree()
REGION = [-97.75, -93.35, 27.8, 31.6]
meta = pd.read_csv(C.INTER / "hcfcd_rain_gauges_all.csv")
basin = gpd.read_file(C.BASIN)
doms = {d: gpd.read_file(C.GIS / "domains" / f"{d}.shp") for d in ("D100", "D200", "D300")}
diag = xr.open_dataset(C.RES / "domain_diag.nc")
scr = pd.read_csv(C.INTER / "gauge_year_screening.csv")
nvalid = scr[scr.valid].groupby("sensor").year.count()
DOM_LS = {"D100": "-", "D200": "--", "D300": ":"}
RES = 1 / 30


def save(fig, name):
    fig.savefig(C.FIG / f"{name}.png")
    fig.savefig(C.FIG / f"{name}.pdf")
    plt.close(fig)


def add_domains(ax, lw=1.1, labels=False):
    for d, g in doms.items():
        ax.add_geometries(g.geometry, crs=PROJ, facecolor="none", edgecolor="black",
                          linewidth=lw, linestyle=DOM_LS[d], zorder=4)
        if labels:
            b = g.total_bounds
            ax.text(b[0] + 0.05, b[3] + 0.03, d, fontsize=8.5, fontweight="bold", va="bottom",
                    transform=PROJ, zorder=5)
    ax.add_geometries(basin.geometry, crs=PROJ, facecolor="none", edgecolor="black",
                      linewidth=1.0, zorder=5)


def map_axes(ax, ext, labels_left=True, lines=True):
    ax.set_extent(ext, crs=PROJ)
    gl = ax.gridlines(draw_labels=True, linewidth=0.3 if lines else 0, color="#bdbdbd", linestyle="-")
    gl.top_labels = gl.right_labels = False
    gl.left_labels = labels_left
    gl.xlabel_style = gl.ylabel_style = {"size": 7.5}
    return gl


# ---------------------------------------------------------------- Figure 1: study area
def cell_fraction_in_basin(lat, lon):
    b = basin.to_crs(32615).geometry.iloc[0]
    frac = np.zeros((len(lat), len(lon)))
    for i, y in enumerate(lat):
        for j, x in enumerate(lon):
            cell = gpd.GeoSeries([box(x - RES / 2, y - RES / 2, x + RES / 2, y + RES / 2)],
                                 crs=4326).to_crs(32615).iloc[0]
            if cell.intersects(b):
                frac[i, j] = cell.intersection(b).area / cell.area
    return frac


def fig_study_area():
    fig = plt.figure(figsize=(7.4, 4.1))
    # both panels share the same width/height ratio (1.158) so they render at the same size
    w, h = 0.45, 0.70
    ax = fig.add_axes([0.02, 0.24, w, h], projection=PROJ)
    map_axes(ax, REGION)
    pc = ax.pcolormesh(diag.longitude, diag.latitude, diag.mean_ams24, cmap="Blues", vmin=80,
                       vmax=180, transform=PROJ, shading="nearest")
    ax.add_feature(cfeature.STATES.with_scale("10m"), edgecolor="#7f7f7f", linewidth=0.4)
    add_domains(ax, labels=True)
    cax = fig.add_axes([0.06, 0.13, w - 0.08, 0.025])
    cb = fig.colorbar(pc, cax=cax, orientation="horizontal")
    cb.set_label("Mean annual-maximum 24-h rainfall, AORC 3.5 km (mm)", fontsize=8)
    ax.set_title("(a) Transposition domains", loc="left")

    # ---- (b) basin, gauges and the analysis grid
    lon_c, lat_c, lw_ = -95.61, 29.69, 0.56
    ext = [lon_c - lw_ / 2, lon_c + lw_ / 2, lat_c - lw_ / 1.158 / 2, lat_c + lw_ / 1.158 / 2]
    ax2 = fig.add_axes([0.53, 0.24, w, h], projection=PROJ)
    map_axes(ax2, ext, lines=False)
    lat, lon = diag.latitude.values, diag.longitude.values
    sel_y = np.where((lat > ext[2] - RES) & (lat < ext[3] + RES))[0]
    sel_x = np.where((lon > ext[0] - RES) & (lon < ext[1] + RES))[0]
    frac = cell_fraction_in_basin(lat[sel_y], lon[sel_x])
    fr = np.ma.masked_where(frac <= 0, frac)
    from matplotlib.colors import LinearSegmentedColormap
    greys = LinearSegmentedColormap.from_list("g", plt.cm.Greys(np.linspace(0.0, 0.75, 256)))
    pc2 = ax2.pcolormesh(lon[sel_x], lat[sel_y], fr, cmap=greys, vmin=0, vmax=1,
                         transform=PROJ, shading="nearest", zorder=1)
    for x in lon[sel_x]:
        ax2.plot([x - RES / 2] * 2, [ext[2] - 1, ext[3] + 1], color="#9e9e9e", lw=0.35, transform=PROJ, zorder=2)
    for y in lat[sel_y]:
        ax2.plot([ext[0] - 1, ext[1] + 1], [y - RES / 2] * 2, color="#9e9e9e", lw=0.35, transform=PROJ, zorder=2)
    ax2.add_geometries(basin.geometry, crs=PROJ, facecolor="none", edgecolor="black", lw=1.4, zorder=5)

    # one example cell, outlined, with the 4 x 4 native AORC cells it aggregates
    ey = sel_y[np.argmin(np.abs(lat[sel_y] - (ext[2] + 0.17 * (ext[3] - ext[2]))))]
    ex = sel_x[np.argmin(np.abs(lon[sel_x] - (ext[0] + 0.25 * (ext[1] - ext[0]))))]
    cx0, cy0 = lon[ex] - RES / 2, lat[ey] - RES / 2
    ax2.add_geometries([box(cx0, cy0, cx0 + RES, cy0 + RES)], crs=PROJ, facecolor="white",
                       edgecolor="black", lw=1.2, zorder=6)
    for k in range(1, 4):
        ax2.plot([cx0 + k * RES / 4] * 2, [cy0, cy0 + RES], color="black", lw=0.4, transform=PROJ, zorder=7)
        ax2.plot([cx0, cx0 + RES], [cy0 + k * RES / 4] * 2, color="black", lw=0.4, transform=PROJ, zorder=7)
    ax2.text(cx0 + RES / 2, cy0 - 0.007, "3.5-km cell = 4 × 4 AORC 0.8-km cells", ha="center", va="top",
             fontsize=7, style="italic", transform=PROJ, zorder=8,
             bbox=dict(fc="white", ec="none", pad=0.6))

    near = meta[(meta.lon > ext[0]) & (meta.lon < ext[1]) & (meta.lat > ext[2]) & (meta.lat < ext[3])].copy()
    near["nv"] = near.sensor.map(nvalid).fillna(0)
    used = near[(near.in_basin | (near.sensor == "420_420")) & (near.nv >= 12)]
    other = near.drop(used.index)
    ax2.scatter(other.lon, other.lat, s=6, color="#8c8c8c", transform=PROJ, zorder=4, lw=0)
    ax2.scatter(used.lon, used.lat, s=22, color="black", edgecolor="white", linewidth=0.7,
                transform=PROJ, zorder=7)
    off = {"485": (-0.010, 0.010), "470": (-0.022, 0.010), "475": (0.000, 0.011),
           "465": (0.007, -0.004), "460": (-0.004, -0.017), "440": (-0.020, 0.008),
           "430": (0.002, 0.009), "435": (0.004, -0.015), "420": (0.013, -0.010),
           "480": (0.006, -0.010), "490": (-0.030, -0.004), "495": (0.006, 0.004)}
    for _, r in used.iterrows():
        k = r.sensor.split("_")[0]
        dx, dy = off.get(k, (0.006, 0.004))
        ax2.text(r.lon + dx, r.lat + dy, k, fontsize=6.5, transform=PROJ, zorder=8,
                 bbox=dict(fc="white", ec="none", pad=0.2, alpha=0.8))
    ax2.plot(C.GAUGE_LON, C.GAUGE_LAT, marker="*", ms=11, color="black", mec="white", mew=0.6,
             transform=PROJ, zorder=9, ls="none")
    # 10-km scale bar
    sb_km = 10 / (111.32 * np.cos(np.deg2rad(lat_c)))
    sx, sy = ext[1] - 0.03 - sb_km, ext[2] + 0.025
    ax2.plot([sx, sx + sb_km], [sy, sy], color="black", lw=2, transform=PROJ, zorder=8)
    ax2.text(sx + sb_km / 2, sy + 0.008, "10 km", ha="center", fontsize=7, transform=PROJ, zorder=8)
    handles = [Line2D([], [], marker="o", ls="none", color="black", mec="white", ms=5,
                      label="Screened gauges (point comparison)"),
               Line2D([], [], marker="o", ls="none", color="#8c8c8c", ms=3, label="Other HCFCD gauges"),
               Line2D([], [], marker="*", ls="none", color="black", ms=9, label="USGS 08075000 (outlet)")]
    ax2.legend(handles=handles, loc="upper left", fontsize=6.5, frameon=True, framealpha=0.95,
               edgecolor="none", borderpad=0.4)
    cax2 = fig.add_axes([0.57, 0.13, w - 0.08, 0.025])
    cb2 = fig.colorbar(pc2, cax=cax2, orientation="horizontal", ticks=[0, 0.25, 0.5, 0.75, 1])
    cb2.set_label("Fraction of 3.5-km cell inside the basin", fontsize=8)
    ax2.set_title("(b) Brays Bayou basin and analysis grid", loc="left")
    save(fig, "fig1_study_area")


# ---------------------------------------------------------------- Figure 2: coast gradient
def fig_coast_gradient():
    dist = diag.dist_coast_km.values
    ams = diag.mean_ams72.values
    m300 = np.load(C.PROC / "domainmask_D300.npy")
    fig, ax = plt.subplots(figsize=(5.6, 3.8))
    ax.scatter(dist[m300], ams[m300], s=3, color="#c8c8c8", lw=0, rasterized=True, zorder=1,
               label="Individual 3.5-km cells (D300)")
    bins = np.arange(0, 211, 15)
    mids = bins[:-1] + 7.5
    for d in ("D100", "D200", "D300"):
        m = np.load(C.PROC / f"domainmask_{d}.npy")
        idx = np.digitize(dist[m], bins)
        med = np.array([np.median(ams[m][idx == i]) if (idx == i).sum() >= 15 else np.nan
                        for i in range(1, len(bins))])
        q25 = np.array([np.percentile(ams[m][idx == i], 25) if (idx == i).sum() >= 15 else np.nan
                        for i in range(1, len(bins))])
        q75 = np.array([np.percentile(ams[m][idx == i], 75) if (idx == i).sum() >= 15 else np.nan
                        for i in range(1, len(bins))])
        st = S.BW_DOMAIN[d]
        if d == "D300":
            ax.fill_between(mids, q25, q75, color=S.SHADE, alpha=0.8, lw=0, zorder=2,
                            label="D300 interquartile range")
        dm = np.nanmean(ams[m])
        ax.plot(mids, med, color="black", ls=st["ls"], marker=st["marker"], mfc=st["mfc"], mec="black",
                ms=4.5, lw=1.3, zorder=4, label=f"{d} binned median (domain mean {dm:.0f} mm)")
    # basin
    wts = np.load(C.PROC / "basin_weights_coarse.npy")          # area weights, sum to 1
    bd = float(np.nansum(dist * wts)); ba = float(np.nansum(ams * wts))
    ax.axvline(bd, color="black", lw=0.8, ls=(0, (1, 2)), zorder=3)
    ax.plot(bd, ba, marker="*", ms=12, color="black", mec="white", mew=0.6, zorder=6, ls="none",
            label=f"Brays Bayou basin ({ba:.0f} mm)")
    ax.set_xlim(0, 205); ax.set_ylim(100, 260)
    ax.set_xlabel("Distance from the coast or open water (km)")
    ax.set_ylabel("Mean annual-maximum 72-h rainfall (mm)")
    S.academic_axes(ax)
    h, l = ax.get_legend_handles_labels()
    ax.legend(h, l, loc="upper right", fontsize=7.2, frameon=True, edgecolor="black", fancybox=False,
              framealpha=1, markerscale=1.0)
    print(f"basin area-weighted mean 72-h AMS {ba:.1f} mm, distance {bd:.1f} km")
    save(fig, "fig2_coast_gradient")


# ---------------------------------------------------------------- Figure 3: point comparisons
def fig_point():
    idf = pd.read_csv(C.INTER / "hist_idf.csv")
    p = idf[idf.scale == "point"].copy()
    piv = p.pivot_table(index=["sensor", "duration_h", "T"], columns="source", values="depth_gev")
    piv["r_native"] = piv["aorc_native_cell"] / piv["gauge"]
    piv["r_coarse"] = piv["aorc_1_30_cell"] / piv["gauge"]
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.8), sharey=True)
    x0 = np.log10(C.DURATIONS)
    for ax, T in zip(axes, (2, 10, 100)):
        sub = piv.xs(T, level="T")
        for col, key, off, colr in (("r_native", "aorc_native", -0.035, S.NAVY),
                                    ("r_coarse", "aorc_1_30", 0.035, S.BRICK)):
            g = sub[col].groupby(level="duration_h")
            med, lo, hi = g.median(), g.quantile(0.1), g.quantile(0.9)
            st = S.BW[key]
            ax.errorbar(x0 + off, med.values, yerr=[med.values - lo.values, hi.values - med.values],
                        color=colr, ls=st["ls"], marker=st["marker"], mfc=colr if st["mfc"] == "black" else "white",
                        mec=colr,
                        ms=5, lw=1.2, elinewidth=0.7, capsize=2.5, capthick=0.7, zorder=3,
                        label=S.SOURCE_LABELS[key] + " / gauge")
        ax.axhline(1, color="black", lw=0.7, ls=(0, (1, 2)), zorder=1)
        ax.set_xticks(x0); ax.set_xticklabels(C.DURATIONS)
        ax.set_xlabel("Duration (h)")
        ax.set_title(f"$T$ = {T} yr", fontsize=9)
        S.academic_axes(ax)
    axes[0].set_ylabel("AORC / gauge return level")
    h, l = axes[0].get_legend_handles_labels()
    fig.legend(h, l, loc="lower center", ncol=2, bbox_to_anchor=(0.5, -0.07), fontsize=8)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    save(fig, "fig3_point_ratios")
    out = piv[["r_native", "r_coarse"]].groupby(level=["duration_h", "T"]).median().unstack("T")
    out.round(3).to_csv(C.INTER / "point_ratio_median.csv")


if __name__ == "__main__":
    fig_study_area()
    fig_coast_gradient()
    fig_point()
    print("figures written")
