import matplotlib as mpl

# categorical slots in fixed order
BLUE, ORANGE, AQUA, YELLOW, MAGENTA, GREEN, VIOLET, RED = (
    "#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")
INK, INK2, MUTED, GRID = "#000000", "#3a3a3a", "#8a8a8a", "#e6e6e6"

SOURCE_COLORS = {"gauge": BLUE, "aorc_native": ORANGE, "aorc_1_30": AQUA, "rainyday": YELLOW}
SOURCE_LABELS = {"gauge": "HCFCD gauges", "aorc_native": "AORC 0.8 km",
                 "aorc_1_30": "AORC 3.5 km", "rainyday": "RainyDay SST"}
SOURCE_MARKERS = {"gauge": "o", "aorc_native": "s", "aorc_1_30": "^", "rainyday": "D"}
DOMAIN_COLORS = {"D100": BLUE, "D200": ORANGE, "D300": AQUA}

# black-and-white encodings: (colour, linestyle, marker, marker face)
BW = {
    "gauge":       dict(color="black", ls="-.", marker="s", mfc="white", mec="black"),
    "aorc_native": dict(color="black", ls="-", marker="s", mfc="black", mec="black"),
    "aorc_1_30":   dict(color="black", ls="--", marker="^", mfc="white", mec="black"),
    "rainyday":    dict(color="black", ls="-", marker="D", mfc="black", mec="black"),
}
BW_DOMAIN = {"D100": dict(ls="-", marker="o", mfc="black"),
             "D200": dict(ls="--", marker="s", mfc="white"),
             "D300": dict(ls=":", marker="^", mfc="white")}
SHADE = "#d9d9d9"          # light grey fill
# deep navy + muted brick red, and a navy sequential ramp
NAVY, BRICK = "#1f3a5f", "#9e2a2b"


def navy_cmap():
    from matplotlib.colors import LinearSegmentedColormap
    return LinearSegmentedColormap.from_list("navy", ["#f2f5f9", "#9fb3c8", "#4a6a8f", NAVY])
SHADE_DARK = "#bdbdbd"


def apply():
    mpl.rcParams.update({
        "font.family": "serif", "font.serif": ["STIXGeneral", "DejaVu Serif"],
        "mathtext.fontset": "stix",
        "font.size": 9, "axes.titlesize": 9.5, "axes.labelsize": 9,
        "axes.edgecolor": INK, "axes.labelcolor": INK, "axes.linewidth": 0.7,
        "xtick.color": INK, "ytick.color": INK, "xtick.labelsize": 8.5, "ytick.labelsize": 8.5,
        "xtick.major.width": 0.7, "ytick.major.width": 0.7,
        "axes.grid": False, "grid.color": GRID, "grid.linewidth": 0.5,
        "axes.spines.top": True, "axes.spines.right": True,
        "lines.linewidth": 1.3, "lines.markersize": 4.5, "legend.frameon": False,
        "legend.fontsize": 8, "figure.dpi": 150, "savefig.dpi": 300,
        "savefig.bbox": "tight", "text.color": INK, "hatch.linewidth": 0.5,
    })


def academic_axes(ax, grid=True):
    """Full black frame, inward ticks on all sides, faint major grid."""
    ax.tick_params(direction="in", which="both", top=True, right=True, length=3.5)
    ax.tick_params(which="minor", length=2)
    for sp in ax.spines.values():
        sp.set_visible(True); sp.set_color("black"); sp.set_linewidth(0.7)
    if grid:
        ax.grid(True, color=GRID, lw=0.5, zorder=0)
        ax.set_axisbelow(True)
