"""common.py -- shared constants, paths and figure style for the Python scripts.

Every script in this folder imports from here, so that the gas constant, the temperatures and the output
folders are defined once. The MATLAB twin of this file is matlab/project_setup.m.

Paths
    DATA_DIR : ../data                  (raw data used by the scripts)
    FIG_DIR  : ../output/python/figures (every figure written by a Python script)
"""
import os
import logging
import numpy as np
import matplotlib

matplotlib.use('Agg')
logging.getLogger('fontTools').setLevel(logging.ERROR)   # silence font-subsetting notices
import matplotlib.pyplot as plt  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DATA_DIR = os.path.join(ROOT, 'data')
FIG_DIR = os.path.join(ROOT, 'output', 'python', 'figures')
os.makedirs(FIG_DIR, exist_ok=True)

# Gas constant (kJ mol^-1 K^-1) and RT at 25 and 37 degC
R = 8.314462618e-3
RT25 = R * 298.15
RT37 = R * 310.15

# Figure style. Sizes are chosen so that, at the width at which each figure is printed in the article,
# no lettering is smaller than the ACS minimum of 4.5 pt. Every plot has a full box (all four axis lines),
# like MATLAB's 'box on'.
plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8, 'axes.titlesize': 8.5, 'legend.fontsize': 7,
                     'xtick.labelsize': 7, 'ytick.labelsize': 7, 'axes.spines.top': True,
                     'axes.spines.right': True, 'font.family': 'serif', 'mathtext.fontset': 'cm',
                     'lines.linewidth': 1.4, 'pdf.fonttype': 42})
BLUE, ORANGE, GREEN, GRAY, INK, RED = '#2A78D6', '#EB6834', '#1BAF7A', '#8a8984', '#222222', '#C0392B'


from matplotlib.patches import ArrowStyle
from matplotlib.path import Path as MplPath


class StealthArrow(ArrowStyle._Base):
    """Stealth/dart arrowhead with an inward '>' back notch instead of a flat base."""
    def __init__(self, head_length=0.68, head_width=0.24, inset=0.36, double=False):
        self.head_length = head_length
        self.head_width = head_width
        self.inset = inset
        self.double = double
        super().__init__()

    def _head_poly(self, x_tip, y_tip, dx, dy, hl, hw, inset):
        L = np.hypot(dx, dy)
        if L == 0:
            return None, (x_tip, y_tip)
        ux, uy = dx / L, dy / L
        nx, ny = -uy, ux
        p_tip = (x_tip, y_tip)
        p_top = (x_tip - hl * ux + hw * nx, y_tip - hl * uy + hw * ny)
        p_notch = (x_tip - hl * (1.0 - inset) * ux, y_tip - hl * (1.0 - inset) * uy)
        p_bot = (x_tip - hl * ux - hw * nx, y_tip - hl * uy - hw * ny)
        return [p_tip, p_top, p_notch, p_bot, p_tip], p_notch

    def transmute(self, path, mutation_size, linewidth):
        hl = self.head_length * mutation_size
        hw = self.head_width * mutation_size
        verts = path.vertices.copy()
        codes = path.codes.copy() if path.codes is not None else None

        x1, y1 = verts[-1]
        x0, y0 = verts[-2]
        head_end, notch_end = self._head_poly(x1, y1, x1 - x0, y1 - y0, hl, hw, self.inset)
        verts[-1] = notch_end

        head_start = None
        if self.double:
            xs0, ys0 = verts[0]
            xs1, ys1 = verts[1]
            head_start, notch_start = self._head_poly(xs0, ys0, xs0 - xs1, ys0 - ys1, hl, hw, self.inset)
            verts[0] = notch_start

        all_paths = [MplPath(verts, codes)]
        all_fills = [False]

        if head_end is not None:
            all_paths.append(MplPath(head_end, [MplPath.MOVETO, MplPath.LINETO, MplPath.LINETO, MplPath.LINETO, MplPath.CLOSEPOLY]))
            all_fills.append(True)

        if self.double and head_start is not None:
            all_paths.append(MplPath(head_start, [MplPath.MOVETO, MplPath.LINETO, MplPath.LINETO, MplPath.LINETO, MplPath.CLOSEPOLY]))
            all_fills.append(True)

        return all_paths, all_fills


def label(ax, s):
    """Panel title, flush left and bold (e.g. 'a  rate law')."""
    ax.set_title(s, loc='left', fontweight='bold')


def save_figure(fig, name, **kw):
    """Write output/python/figures/<name>.pdf and report it."""
    path = os.path.join(FIG_DIR, name + '.pdf')
    fig.savefig(path, **kw)
    plt.close(fig)
    print(f'wrote output/python/figures/{name}.pdf')


def bracket(v, fmt='%g'):
    """Format a vector as MATLAB's mat2str does for integers/floats: [1 2 -4 -3]."""
    return '[' + ' '.join(fmt % x for x in v) + ']'


def read_mansilla():
    """Read data/mansilla2023_figure1.csv (Mansilla et al. 2023, Figure 1 raw data; semicolons, decimal commas).
    Returns (substrate names, S in uM, rate in uM/s) as lists/arrays.  Twin: matlab/read_mansilla.m"""
    import csv
    with open(os.path.join(DATA_DIR, 'mansilla2023_figure1.csv')) as fh:
        rows = [r for r in csv.reader(fh, delimiter=';')][1:]
    sub = [r[0] for r in rows]
    S = np.array([float(r[1].replace(',', '.')) for r in rows])
    v = np.array([float(r[2].replace(',', '.')) for r in rows])
    return sub, S, v
