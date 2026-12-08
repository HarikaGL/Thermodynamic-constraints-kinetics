"""fig_king_altman.py -- SI Section S3, Figure S1 and Table S4: the King-Altman diagram for the triangle
A <-> B <-> C <-> A. Prints the directed spanning trees, the weights D_A, D_B, D_C (checked against Kirchhoff's
matrix-tree theorem), the steady-state fractions and the one-way cycle fluxes J+ and J- for both sets of rate constants
of main text Section 2; then draws (a) the network with its six rate constants, (b) the three spanning trees, (c) each
tree directed towards A, B or C with the product of its rate constants, and (d) the two directions of the cycle.
Writes output/python/figures/fig_king_altman.pdf (used in the SI).  MATLAB twin: matlab/fig_king_altman.m"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, Circle, FancyBboxPatch
from common import BLUE, ORANGE, GREEN, GRAY, INK, StealthArrow, save_figure

# ---------------------------------------------------------------- numbers (SI Table S4)
print('Directed spanning trees (columns T1 = {A-B, B-C}, T2 = {B-C, C-A}, T3 = {C-A, A-B}):')
print('  towards A:  k-2 k-1  +  k2 k3   +  k-1 k3   = D_A')
print('  towards B:  k1 k-2   +  k-3 k-2 +  k3 k1    = D_B')
print('  towards C:  k1 k2    +  k2 k-3  +  k-1 k-3  = D_C')
for name, (k1, km1, k2, km2, k3, km3) in [('consistent (k-3 = 6)', (2, 1, 3, 1, 1, 6)),
                                          ('inconsistent (k-3 = 3)', (2, 1, 3, 1, 1, 3))]:
    tA = [km2*km1, k2*k3, km1*k3]; tB = [k1*km2, km3*km2, k3*k1]; tC = [k1*k2, k2*km3, km1*km3]
    D = [sum(tA), sum(tB), sum(tC)]; Dt = sum(D)
    W = np.array([[-(k1 + km3), km1, k3], [k1, -(km1 + k2), km2], [km3, k2, -(k3 + km2)]], dtype=float)
    Dmt = [round(np.linalg.det(-np.delete(np.delete(W, i, 0), i, 1)), 9) for i in range(3)]   # matrix-tree theorem
    x = np.linalg.solve(np.vstack([W[:2], np.ones(3)]), [0, 0, 1])
    Jp, Jm = k1*k2*k3/Dt, km1*km2*km3/Dt
    print(f'\nTable column: {name}')
    for X, t, d, dm in zip('ABC', (tA, tB, tC), D, Dmt):
        print(f'  D_{X} = {t[0]:g} + {t[1]:g} + {t[2]:g} = {d:g} s^-2   (matrix-tree: {dm:g})')
    print(f'  D = {Dt:g} s^-2; fractions D_X/D = {D[0]/Dt:.3f} {D[1]/Dt:.3f} {D[2]/Dt:.3f} '
          f'(ODE steady state {x[0]:.3f} {x[1]:.3f} {x[2]:.3f})')
    v1 = k1*x[0] - km1*x[1]
    v1 = 0.0 if abs(v1) < 1e-12 else v1                              # round-off at equilibrium
    print(f'  J+ = {k1*k2*k3:g}/{Dt:g} = {Jp:.3f} s^-1, J- = {km1*km2*km3:g}/{Dt:g} = {Jm:.3f} s^-1, J = {Jp - Jm:.3f} s^-1 '
          f'(k1[A] - k-1[B] = {v1:.3f})')
    print(f'  algebra check: k1*D_A - k-1*D_B = {k1*D[0] - km1*D[1]:g} = k1k2k3 - k-1k-2k-3 = {k1*k2*k3 - km1*km2*km3:g}')

# ---------------------------------------------------------------- drawing (SI Figure S1)

P = {'A': np.array([0.0, 0.62]), 'B': np.array([0.55, -0.32]), 'C': np.array([-0.55, -0.32])}
K = {('A', 'B'): r'$k_1$', ('B', 'A'): r'$k_{-1}$', ('B', 'C'): r'$k_2$', ('C', 'B'): r'$k_{-2}$',
     ('C', 'A'): r'$k_3$', ('A', 'C'): r'$k_{-3}$'}
R0 = 0.17                                                   # radius of a state circle


def node(ax, x0, y0, s, sc, hi=False):
    c = Circle((x0 + sc * P[s][0], y0 + sc * P[s][1]), R0 * sc, fc=ORANGE if hi else 'white', ec=INK, lw=1.0,
               alpha=0.9 if hi else 1, zorder=3)
    ax.add_patch(c)
    ax.text(x0 + sc * P[s][0], y0 + sc * P[s][1], s, ha='center', va='center', fontsize=8 if sc < 0.7 else 11,
            fontweight='bold', zorder=4)


def arrow(ax, x0, y0, a, b, sc, col=BLUE, off=0.0, lab=True, lw=1.4, fs=8):
    pa, pb = P[a], P[b]
    d = (pb - pa) / np.linalg.norm(pb - pa); nrm = np.array([-d[1], d[0]])
    s = pa + d * (R0 + 0.04) + nrm * off; e = pb - d * (R0 + 0.04) + nrm * off
    ax.add_patch(FancyArrowPatch((x0 + sc * s[0], y0 + sc * s[1]), (x0 + sc * e[0], y0 + sc * e[1]),
                                 arrowstyle=StealthArrow(0.68, 0.24, 0.36), mutation_scale=9 if sc < 0.7 else 12, color=col, lw=lw, zorder=2, joinstyle='miter'))
    if lab:
        m = (s + e) / 2 + nrm * (0.13 if sc >= 0.6 else 0.2)
        ax.text(x0 + sc * m[0], y0 + sc * m[1], K[(a, b)], ha='center', va='center', fontsize=fs, color=col)


def line(ax, x0, y0, a, b, sc):
    pa, pb = P[a], P[b]; d = (pb - pa) / np.linalg.norm(pb - pa)
    s = pa + d * R0; e = pb - d * R0
    ax.plot([x0 + sc * s[0], x0 + sc * e[0]], [y0 + sc * s[1], y0 + sc * e[1]], color=INK, lw=1.4, zorder=1)


fig = plt.figure(figsize=(7.0, 8.5))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 7.0); ax.set_ylim(-0.8, 7.7); ax.set_aspect('equal'); ax.axis('off')
B = dict(fontsize=8.5, fontweight='bold')
# ---------------------------------------------------------------- (a) the graph with all six constants
ax.text(0.05, 7.55, 'a  the network', **B)
ax.text(0.05, 7.33, '3 states, 3 reversible steps, 6 rate constants', fontsize=7.5, color=GRAY)
for a, b in [('A', 'B'), ('B', 'C'), ('C', 'A')]:
    arrow(ax, 1.25, 6.2, a, b, 1.15, col=BLUE, off=0.105, fs=8.5)
    arrow(ax, 1.25, 6.2, b, a, 1.15, col=GREEN, off=0.105, fs=8.5)
for s_ in 'ABC':
    node(ax, 1.25, 6.2, s_, 1.15)
ax.text(0.15, 5.4, 'blue: forward ($k_1, k_2, k_3$)   green: backward ($k_{-1}, k_{-2}, k_{-3}$)', fontsize=7, color=GRAY)
# ---------------------------------------------------------------- (b) the three spanning trees
ax.text(3.0, 7.55, 'b  the three spanning trees', **B)
ax.text(3.0, 7.33, 'each keeps 2 of the 3 lines: all states joined, no loop', fontsize=7.5, color=GRAY)
for j, (nm, edges, note) in enumerate([('T$_1$', [('A', 'B'), ('B', 'C')], 'C–A removed'),
                                       ('T$_2$', [('B', 'C'), ('C', 'A')], 'A–B removed'),
                                       ('T$_3$', [('C', 'A'), ('A', 'B')], 'B–C removed')]):
    x0 = 3.7 + 1.25 * j
    for a, b in edges:
        line(ax, x0, 6.15, a, b, 0.8)
    for s_ in 'ABC':
        node(ax, x0, 6.15, s_, 0.8)
    ax.text(x0, 6.92, nm, ha='center', fontsize=9, fontweight='bold')
    ax.text(x0, 5.65, note, ha='center', fontsize=7, color=GRAY)
# ---------------------------------------------------------------- (c) trees directed towards each state
ax.text(0.05, 5.05, 'c  point every tree at one state (orange); multiply the rate constants of its arrows', **B)
directed = {'A': [([('C', 'B'), ('B', 'A')], r'$k_{-2}k_{-1}$'), ([('B', 'C'), ('C', 'A')], r'$k_2k_3$'),
                  ([('B', 'A'), ('C', 'A')], r'$k_{-1}k_3$')],
            'B': [([('A', 'B'), ('C', 'B')], r'$k_1k_{-2}$'), ([('A', 'C'), ('C', 'B')], r'$k_{-3}k_{-2}$'),
                  ([('C', 'A'), ('A', 'B')], r'$k_3k_1$')],
            'C': [([('A', 'B'), ('B', 'C')], r'$k_1k_2$'), ([('B', 'C'), ('A', 'C')], r'$k_2k_{-3}$'),
                  ([('B', 'A'), ('A', 'C')], r'$k_{-1}k_{-3}$')]}
for j, nm in enumerate(['T$_1$', 'T$_2$', 'T$_3$']):
    ax.text(1.9 + 1.25 * j, 4.75, nm, ha='center', fontsize=8.5, fontweight='bold')
for i, X in enumerate('ABC'):
    y0 = 4.2 - 1.2 * i
    ax.text(0.05, y0, f'towards {X}', fontsize=8.5, fontweight='bold', va='center')
    for j, (edges, prod) in enumerate(directed[X]):
        x0 = 1.9 + 1.25 * j
        for a, b in edges:
            arrow(ax, x0, y0, a, b, 0.62, col=BLUE, lab=False, lw=1.3)
        for s_ in 'ABC':
            node(ax, x0, y0, s_, 0.62, hi=(s_ == X))
        ax.text(x0, y0 - 0.5, prod, ha='center', fontsize=8.5)
        if j < 2:
            ax.text(x0 + 0.625, y0 - 0.5, '+', ha='center', fontsize=9)
    ax.text(4.95, y0 - 0.5, r'$= D_%s$' % X, ha='left', fontsize=9, fontweight='bold')
# ---------------------------------------------------------------- conservation of total concentration
ax.add_patch(FancyBboxPatch((0.05, 0.12), 6.85, 1.0, boxstyle='round,pad=0,rounding_size=0.08',
                            fc='#FFF4E5', ec=ORANGE, lw=1.0, zorder=0))
ax.text(0.2, 0.98, 'conservation relation', fontsize=8.5, fontweight='bold', color=ORANGE, va='top')
ax.text(0.2, 0.74, r'$[\mathrm{A}] + [\mathrm{B}] + [\mathrm{C}] = C_T$ (constant): every step turns one isomer into another, '
        r'so $d([\mathrm{A}]+[\mathrm{B}]+[\mathrm{C}])/dt = 0$', fontsize=8, va='top')
ax.text(0.2, 0.47, r'tree sums fix the ratios, $[\mathrm{A}] : [\mathrm{B}] : [\mathrm{C}] = D_A : D_B : D_C$;  '
        r'$C_T$ fixes the scale:  $[X] = C_T\,D_X/D$,  $D = D_A + D_B + D_C$', fontsize=8, va='top')
# ---------------------------------------------------------------- (d) the two cycles
ax.text(0.05, -0.08, 'd  the cycle in its two directions', **B)
for x0, edges, col, txt in [(0.55, [('A', 'B'), ('B', 'C'), ('C', 'A')], BLUE, r'$J^+ = C_T\,k_1k_2k_3/D$'),
                            (3.8, [('B', 'A'), ('C', 'B'), ('A', 'C')], GREEN, r'$J^- = C_T\,k_{-1}k_{-2}k_{-3}/D$')]:
    for a, b in edges:
        arrow(ax, x0, -0.52, a, b, 0.42, col=col, lab=False, lw=1.3)
    for s_ in 'ABC':
        node(ax, x0, -0.52, s_, 0.42)
    ax.text(x0 + 0.42, -0.52, txt, fontsize=9, va='center')
save_figure(fig, 'fig_king_altman')
