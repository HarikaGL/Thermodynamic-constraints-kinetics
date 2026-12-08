"""fig_bibi.py -- Main text Figure 6 (Section 5.1). (a) The random-order mechanism A + B <=> P + Q as a graph: seven
enzyme states and nine reversible steps, each drawn as a pair of arrows, forward direction (as defined in main text
Table 4) in blue and reverse direction in orange. (b) The two empty routes drawn as closed cycles, read once around;
on each edge the arrow used by the cycle is bold (blue = step run forward, factor K; orange = run in reverse,
factor 1/K) and the other direction is faint. Product of the factors in the centre.
Writes output/python/figures/fig_bibi.pdf (used in the article).  MATLAB twin: matlab/fig_bibi.m"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib.path import Path
from common import BLUE, ORANGE, StealthArrow, save_figure
from bibi_model import KF, KB, L1, L2, prod

FWD, REV = BLUE, ORANGE
BLACK = '#111111'
STATE_FILL = '#E6EFFA'
STATE_EDGE = '#1F4E79'

plt.rcParams.update({'font.family': 'serif', 'mathtext.fontset': 'stix', 'text.color': BLACK})

P = {'EAB': (0.0, 0.0), 'EA': (2.6, 1.7), 'EB': (2.6, -1.7), 'E': (5.2, 0.0),
     'EP': (7.8, 1.7), 'EQ': (7.8, -1.7), 'EPQ': (10.4, 0.0)}
LAB = {'E': 'E', 'EA': r'E$\cdot$A', 'EB': r'E$\cdot$B', 'EAB': r'E$\cdot$A$\cdot$B', 'EPQ': r'E$\cdot$P$\cdot$Q',
       'EP': r'E$\cdot$P', 'EQ': r'E$\cdot$Q'}
STEPS = [(1, 'E', 'EA'), (2, 'EA', 'EAB'), (3, 'E', 'EB'), (4, 'EB', 'EAB'), (5, 'EAB', 'EPQ'),
         (6, 'EPQ', 'EP'), (7, 'EP', 'E'), (8, 'EPQ', 'EQ'), (9, 'EQ', 'E')]
W = {s: 0.62 + 0.19 * len(LAB[s].replace('$', '').replace('\\cdot', '.')) for s in P}
H = 0.48
OFF = 0.145

fig = plt.figure(figsize=(7.2, 6.35))
ax = fig.add_axes([0.0, 0.405, 1.0, 0.59])
axb = fig.add_axes([0.0, 0.01, 1.0, 0.385])
ax.set_xlim(-1.05, 11.45); ax.set_ylim(-4.05, 2.55); ax.set_aspect('equal'); ax.axis('off')
ax.text(-0.98, 2.35, '(a)', fontsize=11, fontweight='bold', color=BLACK)


def edge_point(a, b):
    (xa, ya), (xb, yb) = P[a], P[b]
    dx, dy = xb - xa, yb - ya
    t = min((W[a] / 2 + 0.08) / abs(dx) if dx else 1e9, (H / 2 + 0.1) / abs(dy) if dy else 1e9)
    return np.array([xa + t * dx, ya + t * dy])


def arrow(axh, s, e, col, lw=1.4, alpha=1.0, ms=11, **kw):
    axh.add_patch(FancyArrowPatch(tuple(s), tuple(e), arrowstyle=StealthArrow(0.68, 0.24, 0.36), mutation_scale=ms, color=col, lw=lw,
                                  alpha=alpha, zorder=2, shrinkA=0, shrinkB=0, joinstyle='miter', **kw))


for n, a, b in STEPS:
    if n == 5:      # catalysis: two arcs below the scheme, forward (outer) and reverse (inner)
        y0 = P[a][1] - H / 2 - 0.04
        def route(x0, x1, yb):
            pth = Path([(x0, y0), (x0, yb), (x1, yb), (x1, y0)], [Path.MOVETO, Path.LINETO, Path.LINETO, Path.LINETO])
            return pth
        for x0, x1, yb, col in [(P[a][0] - 0.3, P[b][0] + 0.3, -2.85, FWD), (P[b][0] - 0.3, P[a][0] + 0.3, -2.35, REV)]:
            ax.add_patch(FancyArrowPatch(path=route(x0, x1, yb), arrowstyle=StealthArrow(0.68, 0.24, 0.36), mutation_scale=11, color=col,
                                         lw=1.4, zorder=2, joinstyle='miter'))
        ax.text(5.2, -3.26, '5  catalysis (A + B $\\rightleftharpoons$ P + Q on the enzyme)', ha='center', va='center',
                fontsize=9.5, color=BLACK, fontweight='bold', bbox=dict(fc='white', ec='none', pad=0.5), zorder=5)
        continue
    s, e = edge_point(a, b), edge_point(b, a)
    d = (e - s) / np.linalg.norm(e - s); nrm = np.array([-d[1], d[0]])
    arrow(ax, s + OFF * nrm, e + OFF * nrm, FWD)          # forward, as defined in main text Table 4
    arrow(ax, e - OFF * nrm, s - OFF * nrm, REV)          # reverse
    m = (s + e) / 2 + 0.42 * nrm
    ax.text(*m, str(n), ha='center', va='center', fontsize=9.5, color=BLACK, fontweight='bold',
            bbox=dict(fc='white', ec='none', pad=0.4), zorder=5)

for s, (x, y) in P.items():
    ax.add_patch(FancyBboxPatch((x - W[s] / 2, y - H / 2), W[s], H, boxstyle='round,pad=0.02,rounding_size=0.12',
                                fc=STATE_FILL, ec=STATE_EDGE, lw=1.0, zorder=3))
    ax.text(x, y, LAB[s], ha='center', va='center', fontsize=9.5, fontweight='bold', color=BLACK, zorder=4)

ax.text(2.6, 0.0, f'L1\n{prod(KF, KB, L1):.2f}', ha='center', va='center', fontsize=10, color=BLACK, fontweight='bold')
ax.text(7.8, 0.0, f'L2\n{prod(KF, KB, L2):.2f}', ha='center', va='center', fontsize=10, color=BLACK, fontweight='bold')
ax.legend(handles=[Line2D([0], [0], color=FWD, lw=1.6, marker='>', markersize=5.5, label='forward direction (Table 4)'),
                   Line2D([0], [0], color=REV, lw=1.6, marker='<', markersize=5.5, label='reverse direction')],
          loc='lower left', bbox_to_anchor=(0.0, 0.0), frameon=False, fontsize=8.5, labelcolor=BLACK, ncol=2)
ax.text(11.38, -3.82, 'L1: steps 1, 2, $-$4, $-$3;   L2: 6, 7, $-$9, $-$8', ha='right', va='center',
        fontsize=8.5, color=BLACK)

# ---------- panel b: the two empty routes as closed cycles ----------
K = KF / KB
SH = LAB
CYC = [('L1', ['E', 'EA', 'EAB', 'EB'], L1), ('L2', ['EPQ', 'EP', 'E', 'EQ'], L2)]
axb.set_xlim(0, 12); axb.set_ylim(-0.78, 3.72); axb.set_aspect('equal'); axb.axis('off')
axb.text(0.05, 3.48, '(b)', fontsize=11, fontweight='bold', color=BLACK)
corner = np.array([[-1.65, 1.15], [1.65, 1.15], [1.65, -1.15], [-1.65, -1.15]])   # read clockwise
for i, (nm, st, sg) in enumerate(CYC):
    cx, cy = 3.0 + 6.0 * i, 1.78
    pts = corner + [cx, cy]; pr = 1.0
    for j in range(4):
        p0, p1 = pts[j], pts[(j + 1) % 4]
        d = (p1 - p0) / np.linalg.norm(p1 - p0); g = 0.68 if abs(d[0]) > 0.5 else 0.38
        nrm = np.array([-d[1], d[0]])            # outward for a clockwise cycle
        n = abs(sg[j]); used = FWD if sg[j] > 0 else REV; unused = REV if sg[j] > 0 else FWD
        arrow(axb, p0 + g * d + 0.12 * nrm, p1 - g * d + 0.12 * nrm, used, lw=1.7, ms=11)      # direction read
        arrow(axb, p1 - g * d - 0.12 * nrm, p0 + g * d - 0.12 * nrm, unused, lw=0.9, alpha=0.35, ms=7.5)
        f = K[n - 1] if sg[j] > 0 else 1 / K[n - 1]; pr *= f
        lab = (f'+{n}: $K_{{{n}}}$ = {K[n-1]:.3g}' if sg[j] > 0 else f'$-${n}: 1/$K_{{{n}}}$ = 1/{K[n-1]:.3g}')
        rot = 0 if abs(d[0]) > 0.5 else 90
        axb.text(*((p0 + p1) / 2 + (0.34 if rot == 0 else 0.30) * nrm), lab, ha='center', va='center',
                 fontsize=8.5, color=used, rotation=rot)
    for j, q in enumerate(st):
        axb.text(*pts[j], SH[q], ha='center', va='center', fontsize=8.5, fontweight='bold', color=BLACK,
                 bbox=dict(boxstyle='round,pad=0.22', fc=STATE_FILL, ec=STATE_EDGE, lw=0.9))
    axb.text(cx, cy + 0.18, nm, ha='center', va='center', fontsize=10, color=BLACK, fontweight='bold')
    axb.text(cx, cy - 0.24, f'product = {pr:.3f}', ha='center', va='center', fontsize=9, color=BLACK)
axb.text(0.1, -0.12, 'Bold arrow: direction in which the cycle is read (blue, step run forward, factor $K$;\n'
         'orange, step run in reverse, factor $1/K$). Faint arrow: the other direction of the same reversible step.',
         fontsize=8.5, color=BLACK, va='top')
print(f'fig_bibi: L1 = {prod(KF, KB, L1):.3f}, L2 = {prod(KF, KB, L2):.3f}')
save_figure(fig, 'fig_bibi', bbox_inches='tight', pad_inches=0.05)
