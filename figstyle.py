"""Shared figure style for the manuscript and SI.

Every figure is drawn at its final printed width so that text prints at the
size set here (no rescaling in LaTeX). Colors carry one meaning each:

* wells        -> WELL_COLORS (fixed identity across every figure)
* water-year precipitation (and the years it labels) -> PRECIP_CMAP
* secondary sequential variables (e.g. event duration) -> GREY_CMAP
"""
from pathlib import Path

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

# --- Page geometry (inches) -------------------------------------------------
FULL_WIDTH = 5.5          # \textwidth of the AGU manuscript template (397.5 pt)
HALF_WIDTH = 2.7

# --- Type --------------------------------------------------------------------
FONT = 'Arial'
SIZE = 8                  # axis labels, legend, body text
SMALL = 7                 # tick labels, annotations
LABEL = 9                 # panel letters

# --- Semantic colors -----------------------------------------------------
INK = '#222222'           # text, axes, primary data
MUTED = '#8a8a8a'         # reference lines, secondary marks
FAINT = '#d9d9d9'         # connectors, bands
RUNOFF = '#222222'        # streamflow / runoff line
RUNOFF_FILL = '#c9d6e3'   # integrated runoff area
GW_HIGH = '#2b7bba'       # spring (maximum) water table
GW_LOW = '#0b2f5b'        # late-summer (minimum) water table
GW_BAND = '#cfe3f3'       # seasonally drained aquifer
ACCENT = '#1d3557'        # single-series markers

# Wells ordered from stream to ridge by surveyed surface elevation.
# Transect wells (1, 3, 5, 6, 7, 10, 15) get saturated hues that sweep
# blue -> green -> gold -> red along the hillslope; off-transect wells get
# distinct mid-tone hues. No light tints, so every line reads on white.
WELL_COLORS = {
    1: '#1f4e9c',
    12: '#56a0d3',
    2: '#1a9e9e',
    13: '#6a3d9a',
    3: '#2e8b57',
    14: '#b05fc4',
    5: '#7fa82d',
    6: '#d19a00',
    7: '#e8650a',
    16: '#8d6e63',
    10: '#cc2b2b',
    15: '#7b2d26',
}

PRECIP_CMAP = LinearSegmentedColormap.from_list(
    'wy_precip', ['#c97b2a', '#9a9a52', '#3f86a8', '#1d3557'])
# One fixed scale so a given year has the same color in every figure.
PRECIP_NORM = mpl.colors.Normalize(1000, 3400)


def precip_color(mm):
    return PRECIP_CMAP(PRECIP_NORM(mm))


GREY_CMAP = LinearSegmentedColormap.from_list('grey_ramp', ['#c4c4c4', '#1a1a1a'])


def use():
    """Apply the manuscript style globally."""
    mpl.rcParams.update({
        'font.family': 'sans-serif',
        'font.sans-serif': [FONT, 'Helvetica', 'DejaVu Sans'],
        'font.size': SIZE,
        'axes.titlesize': SIZE,
        'axes.labelsize': SIZE,
        'xtick.labelsize': SMALL,
        'ytick.labelsize': SMALL,
        'legend.fontsize': SMALL,
        'legend.frameon': False,
        'legend.handlelength': 1.6,
        'legend.borderaxespad': 0.2,
        'mathtext.fontset': 'custom',
        'mathtext.rm': FONT,
        'mathtext.it': f'{FONT}:italic',
        'mathtext.bf': f'{FONT}:bold',
        'text.color': INK,
        'axes.labelcolor': INK,
        'axes.edgecolor': INK,
        'axes.linewidth': 0.6,
        'axes.spines.top': False,
        'axes.spines.right': False,
        'axes.grid': False,
        'axes.axisbelow': True,
        'axes.labelpad': 3,
        'xtick.color': INK,
        'ytick.color': INK,
        'xtick.major.width': 0.6,
        'ytick.major.width': 0.6,
        'xtick.minor.width': 0.4,
        'ytick.minor.width': 0.4,
        'xtick.major.size': 3,
        'ytick.major.size': 3,
        'xtick.minor.size': 1.8,
        'ytick.minor.size': 1.8,
        'xtick.major.pad': 2,
        'ytick.major.pad': 2,
        'lines.linewidth': 1.0,
        'lines.markersize': 4,
        'scatter.edgecolors': 'face',
        'figure.dpi': 150,
        'savefig.dpi': 300,
        'savefig.facecolor': 'white',
        'savefig.bbox': 'standard',
        'pdf.fonttype': 42,
        'ps.fonttype': 42,
    })


def halo(width=2.0):
    """White outline so labels stay legible over data."""
    from matplotlib import patheffects
    return [patheffects.withStroke(linewidth=width, foreground='white')]


def panel(ax, letter, title=None, x=0.0, y=1.0, pad=5):
    """Bold panel letter at the top-left of the axes, optional short title after it."""
    ax.annotate(letter, xy=(x, y), xycoords='axes fraction', xytext=(0, pad),
                textcoords='offset points', ha='left', va='bottom',
                fontsize=LABEL, fontweight='bold', color=INK)
    if title:
        ax.annotate(title, xy=(x, y), xycoords='axes fraction', xytext=(LABEL + 2, pad),
                    textcoords='offset points', ha='left', va='bottom',
                    fontsize=SIZE, color=INK)


def log_axis(ax, which='y', labels=None):
    """Plain-number log axis (0.1, 1, 10) with unlabeled minor ticks."""
    axis = ax.yaxis if which == 'y' else ax.xaxis
    (ax.set_yscale if which == 'y' else ax.set_xscale)('log')
    if labels is not None:
        axis.set_major_locator(mpl.ticker.FixedLocator(labels))
    else:
        axis.set_major_locator(LogLocator(base=10))
    axis.set_minor_locator(LogLocator(base=10, subs=np.arange(2, 10)))
    axis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
    axis.set_minor_formatter(NullFormatter())


def spread(values, min_gap):
    """Shift sorted label positions apart by at least min_gap, keeping their mean."""
    values = np.asarray(values, float)
    order = np.argsort(values)
    pos = values[order].copy()
    for _ in range(200):
        moved = False
        for i in range(1, len(pos)):
            gap = pos[i] - pos[i - 1]
            if gap < min_gap:
                shift = (min_gap - gap) / 2
                pos[i - 1] -= shift
                pos[i] += shift
                moved = True
        if not moved:
            break
    out = np.empty_like(pos)
    out[order] = pos
    return out


def end_labels(ax, x, ys, texts, colors, min_gap_pt=8.5, dx_pt=3, fontsize=SMALL,
               inverted=False, ha='left', weight='normal'):
    """Label line ends directly, nudging labels apart so they never collide.

    x is in data coordinates; ys are data y values at x.
    """
    import datetime as _dt
    if isinstance(x, (_dt.datetime, _dt.date, np.datetime64)):
        x = mpl.dates.date2num(x)
    fig = ax.figure
    fig.canvas.draw()
    trans = ax.transData
    pts = np.array([trans.transform((x, y))[1] for y in ys])  # display px
    gap_px = min_gap_pt * fig.dpi / 72
    new = spread(pts, gap_px)
    inv = ax.transData.inverted()
    for y_px, t, c in zip(new, texts, colors):
        y_data = inv.transform((trans.transform((x, 0))[0], y_px))[1]
        ax.annotate(t, xy=(x, y_data), xytext=(dx_pt if ha == 'left' else -dx_pt, 0),
                    textcoords='offset points', ha=ha, va='center', fontsize=fontsize,
                    color=c, fontweight=weight, annotation_clip=False)


def save(fig, path_stem):
    """Write vector PDF (manuscript) and 300 dpi PNG (preview) side by side."""
    path_stem = Path(path_stem)
    path_stem.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path_stem.with_suffix('.pdf'))
    fig.savefig(path_stem.with_suffix('.png'), dpi=300)
