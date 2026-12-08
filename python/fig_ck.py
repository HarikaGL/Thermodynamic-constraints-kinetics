"""fig_ck.py -- SI Section S7.3, Figure S4: creatine kinase (Morrison & James 1965).
(a) The rapid-equilibrium random mechanism with two dead-end complexes as a graph: nine enzyme states and thirteen
reversible steps, each drawn as a pair of arrows (forward direction as in SI Table S13, blue; reverse, orange); the
four empty routes L1-L4 are labelled with their products. (b) L1-L4 drawn as closed cycles, read once around: the bold
arrow is the direction used (blue = step run forward, orange = run in reverse), the faint arrow the other direction;
each edge carries the factor it contributes, in Morrison and James's dissociation constants.
Writes output/python/figures/fig_ck.pdf (used in the SI).  Model in ck_model.py.  MATLAB twin: matlab/fig_ck.m"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch
from matplotlib.lines import Line2D
from matplotlib.path import Path
from ck_model import STEPS, KD, prod, kstep
from ck_model import LOOPS as _LOOPS
from common import BLUE, ORANGE, GRAY, INK, StealthArrow, save_figure

LOOPS = dict(_LOOPS)

FWD, REV = BLUE, ORANGE
P = {'EAB': (0.0, 0.0), 'EA': (2.6, 1.7), 'EB': (2.6, -1.7), 'E': (5.2, 0.0), 'EP': (7.8, 1.7), 'EQ': (7.8, -1.7),
     'EPQ': (10.4, 0.0), 'EAP': (5.2, 3.3), 'EBQ': (5.2, -3.3)}
LAB = {'E': 'E', 'EA': r'E$\cdot$A', 'EB': r'E$\cdot$B', 'EAB': r'E$\cdot$A$\cdot$B', 'EPQ': r'E$\cdot$P$\cdot$Q',
       'EP': r'E$\cdot$P', 'EQ': r'E$\cdot$Q', 'EAP': r'E$\cdot$A$\cdot$P', 'EBQ': r'E$\cdot$B$\cdot$Q'}
DEAD = {'EAP', 'EBQ'}
W = {s: 0.55 + 0.17 * len(LAB[s].replace('$', '').replace('\\cdot', '.')) for s in P}
H = 0.44; OFF = 0.14

fig = plt.figure(figsize=(7.0, 9.4))
ax = fig.add_axes([0.0, 0.47, 1.0, 0.53]); axb = fig.add_axes([0.0, 0.0, 1.0, 0.45])
ax.set_xlim(-1.0, 11.4); ax.set_ylim(-5.5, 3.9); ax.set_aspect('equal'); ax.axis('off')
ax.text(-0.95, 3.7, 'a', fontsize=10, fontweight='bold')


def edge_point(a, b):
    (xa, ya), (xb, yb) = P[a], P[b]
    dx, dy = xb - xa, yb - ya
    t = min((W[a] / 2 + 0.08) / abs(dx) if dx else 1e9, (H / 2 + 0.1) / abs(dy) if dy else 1e9)
    return np.array([xa + t * dx, ya + t * dy])


def arrow(axh, s, e, col, lw=1.4, alpha=1.0, ms=10):
    axh.add_patch(FancyArrowPatch(tuple(s), tuple(e), arrowstyle=StealthArrow(0.68, 0.24, 0.36), mutation_scale=ms,
                                  color=col, lw=lw, alpha=alpha, zorder=2, shrinkA=0, shrinkB=0, joinstyle='miter'))


for n, (a, b, kind, sym) in STEPS.items():
    if n == 5:      # catalysis: routed below everything, forward (outer) and reverse (inner)
        y0 = -H / 2 - 0.04
        for x0, x1, yb, col in [(P[a][0] - 0.3, P[b][0] + 0.3, -4.5, FWD), (P[b][0] - 0.3, P[a][0] + 0.3, -4.15, REV)]:
            pth = Path([(x0, y0), (x0, yb), (x1, yb), (x1, y0)], [Path.MOVETO] + [Path.LINETO] * 3)
            ax.add_patch(FancyArrowPatch(path=pth, arrowstyle=StealthArrow(0.68, 0.24, 0.36), mutation_scale=10, color=col, lw=1.4, zorder=2, joinstyle='miter'))
        ax.text(5.2, -4.85, '5  catalysis (E$\\cdot$A$\\cdot$B $\\rightleftharpoons$ E$\\cdot$P$\\cdot$Q)', ha='center', va='center',
                fontsize=8, color=INK, fontweight='bold')
        continue
    s, e = edge_point(a, b), edge_point(b, a)
    d = (e - s) / np.linalg.norm(e - s); nrm = np.array([-d[1], d[0]])
    arrow(ax, s + OFF * nrm, e + OFF * nrm, FWD)
    arrow(ax, e - OFF * nrm, s - OFF * nrm, REV)
    m = (s + e) / 2 + 0.40 * nrm
    ax.text(*m, str(n), ha='center', va='center', fontsize=8, color=INK, fontweight='bold',
            bbox=dict(fc='white', ec='none', pad=0.4), zorder=5)
for s, (x, y) in P.items():
    ax.add_patch(FancyBboxPatch((x - W[s] / 2, y - H / 2), W[s], H, boxstyle='round,pad=0.02,rounding_size=0.12',
                                fc='#ece7f3' if s in DEAD else '#f4f4f2', ec=INK, lw=0.9, zorder=3,
                                ls='--' if s in DEAD else '-'))
    ax.text(x, y, LAB[s], ha='center', va='center', fontsize=8, zorder=4)
for nm, (x, y) in {'L1': (2.6, 0.0), 'L2': (7.8, 0.0), 'L3': (5.2, 1.55), 'L4': (5.2, -1.55)}.items():
    ax.text(x, y, f'{nm}\n{prod(LOOPS[nm]):.2f}', ha='center', va='center', fontsize=8, color=INK, fontweight='bold')
ax.text(10.9, 3.15, 'dead-end complexes\n(dashed boxes)', ha='right', va='center', fontsize=7.2, color=GRAY)
ax.legend(handles=[Line2D([0], [0], color=FWD, lw=1.6, marker='>', markersize=5, label='forward direction (Table S13)'),
                   Line2D([0], [0], color=REV, lw=1.6, marker='<', markersize=5, label='reverse direction')],
          loc='lower left', bbox_to_anchor=(0.0, -0.02), frameon=False, fontsize=7, ncol=2)
ax.text(11.35, -5.35, 'A = MgADP$^-$, B = phosphocreatine,\nP = creatine, Q = MgATP$^{2-}$', ha='right', va='center', fontsize=7, color=GRAY)

# ---------- panel b: L1-L4 as closed cycles ----------
SYM = {'Kia': 'K_{ia}', 'Kb': 'K_b', 'Kib': 'K_{ib}', 'Ka': 'K_a', 'Kq': 'K_q', 'Kip': 'K_{ip}', 'Kp': 'K_p',
       'Kiq': 'K_{iq}', 'KIp': 'K_{Ip}', 'KIa': 'K_{Ia}', 'KIq': 'K_{Iq}', 'KIb': 'K_{Ib}'}


def factor_label(sg):
    n = abs(sg); a, b, kind, sym = STEPS[n]
    inv = (kind == 'bind') == (sg > 0)          # binding forward or release reversed -> 1/Kd
    sgn = '+' if sg > 0 else '$-$'
    return (f'{sgn}{n}: $1/{SYM[sym]}$ = 1/{KD[sym]:g}' if inv else f'{sgn}{n}: ${SYM[sym]}$ = {KD[sym]:g}')


axb.set_xlim(0, 12); axb.set_ylim(-6.9, 4.6); axb.set_aspect('equal'); axb.axis('off')
axb.text(0.05, 4.4, 'b', fontsize=10, fontweight='bold')
CYC = [('L1', 'substrate box'), ('L2', 'product box'), ('L3', r'E$\cdot$A$\cdot$P box'), ('L4', r'E$\cdot$B$\cdot$Q box')]
corner = np.array([[-2.0, 1.75], [2.0, 1.75], [2.0, -1.75], [-2.0, -1.75]])   # read clockwise
CENTRES = [(2.9, 2.1), (8.9, 2.1), (2.9, -3.55), (8.9, -3.55)]


def cycle_states(path):
    st = []; cur = None
    for sg in path:
        a, b, _, _ = STEPS[abs(sg)]
        frm, to = (a, b) if sg > 0 else (b, a)
        st.append(frm)
    return st


for (nm, title), (cx, cy) in zip(CYC, CENTRES):
    path = LOOPS[nm]; st = cycle_states(path); pts = corner + [cx, cy]
    for j in range(4):
        p0, p1 = pts[j], pts[(j + 1) % 4]
        d = (p1 - p0) / np.linalg.norm(p1 - p0); g = 0.66 if abs(d[0]) > 0.5 else 0.34
        nrm = np.array([-d[1], d[0]])
        used = FWD if path[j] > 0 else REV; unused = REV if path[j] > 0 else FWD
        arrow(axb, p0 + g * d + 0.12 * nrm, p1 - g * d + 0.12 * nrm, used, lw=1.7, ms=9)
        arrow(axb, p1 - g * d - 0.12 * nrm, p0 + g * d - 0.12 * nrm, unused, lw=0.9, alpha=0.35, ms=6)
        rot = 0 if abs(d[0]) > 0.5 else 90
        axb.text(*((p0 + p1) / 2 + (0.3 if rot == 0 else 0.38) * nrm), factor_label(path[j]), ha='center',
                 va='center', fontsize=7.0, color=used, rotation=rot)
    for j, q in enumerate(st):
        axb.text(*pts[j], LAB[q], ha='center', va='center', fontsize=7.2,
                 bbox=dict(boxstyle='round,pad=0.18', fc='#ece7f3' if q in DEAD else '#f4f4f2', ec=INK, lw=0.7))
    axb.text(cx, cy + 0.3, nm, ha='center', va='center', fontsize=9, color=INK, fontweight='bold')
    axb.text(cx, cy - 0.05, title, ha='center', va='center', fontsize=7, color=INK)
    axb.text(cx, cy - 0.4, f'product = {prod(path):.2f}', ha='center', va='center', fontsize=7.3, color=INK)
axb.text(0.1, -6.85, 'Bold arrow: direction in which the cycle is read (blue, step run forward; orange, run in reverse).\n'
         'Faint arrow: the other direction of the same reversible step. Factors: a binding step contributes $1/K$\n'
         '(dissociation constant $K$, mM) when run forward and $K$ when run in reverse; a release step the opposite.',
         fontsize=7.0, color=GRAY, va='bottom')
print('fig_ck: ' + ', '.join(f'{k} = {prod(v):.3f}' for k, v in LOOPS.items()))
save_figure(fig, 'fig_ck', bbox_inches='tight')
