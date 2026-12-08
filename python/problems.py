"""problems.py -- SI Section S1: numerical answers to Problems 1-10, in the order of the SI.
RT = 2.479 kJ/mol at 25 degC and 2.579 kJ/mol at 37 degC (computed from R).  MATLAB twin: matlab/problems.m"""
import numpy as np
from common import RT25, RT37


def steady_triangle(k1, km1, k2, km2, k3, km3):
    """Steady-state fractions [A], [B], [C] of the triangle (total = 1)."""
    W = np.array([[-(k1+km3), km1, k3], [k1, -(km1+k2), km2], [km3, k2, -(k3+km2)]])
    return np.linalg.solve(np.vstack([W[:2], np.ones(3)]), [0, 0, 1])


# P1: detailed balance or only global balance?
k1, km1, k2, km2, k3, km3 = 1.0, 2.0, 2.0, 1.0, 3.0, 1.0
A, B, C = steady_triangle(k1, km1, k2, km2, k3, km3)
print(f'P1: fractions {A:.3f} {B:.3f} {C:.3f}; removal of A {(k1+km3)*A:.3f}, formation {km1*B + k3*C:.3f}')
print(f'    A<->B {k1*A:.3f} / {km1*B:.3f}, B<->C {k2*B:.3f} / {km2*C:.3f}, C<->A {k3*C:.3f} / {km3*A:.3f}; '
      f'J = {k1*A - km1*B:.3f}; Gamma = {k1*k2*k3/(km1*km2*km3):g}')
# P2: close the triangle of the main text with k3 = 2
k1, km1, k2, km2, k3 = 2.0, 1.0, 3.0, 1.0, 2.0
km3 = k1*k2*k3/(km1*km2)
A, B, C = steady_triangle(k1, km1, k2, km2, k3, km3)
print(f'P2: k-3 = {km3:g} s^-1; equilibrium fractions {A:.3f} {B:.3f} {C:.3f}')
# P3: square with a diagonal, K1 = 2, K2 = 3, K3 = 4
K1, K2, K3 = 2.0, 3.0, 4.0
K5 = K1*K2; K4 = 1/(K5*K3)
print(f'P3: 5 reactions, rank 3 -> 2 independent loops; K5 = {K5:g}, K4 = {K4:.3f}; outer loop K1K2K3K4 = {K1*K2*K3*K4:g}')
# P4: one-way cycle fluxes for the triangle of P1
k1, km1, k2, km2, k3, km3 = 1.0, 2.0, 2.0, 1.0, 3.0, 1.0
DA = k2*k3 + km1*k3 + km1*km2; DB = k3*k1 + km2*k1 + km2*km3; DC = k1*k2 + km3*k2 + km3*km1; D = DA + DB + DC
print(f'P4: D_A = {DA:g}, D_B = {DB:g}, D_C = {DC:g}, D = {D:g}; J+ = {k1*k2*k3/D:.3f}, J- = {km1*km2*km3/D:.3f}, '
      f'J = {(k1*k2*k3 - km1*km2*km3)/D:.3f}, J+/J- = {k1*k2*k3/(km1*km2*km3):g}')
# P5: Haldane from detailed balance alone (numerical check with the PGI constants of the main text)
k1, km1, k2, km2, ET = 100.0, 200.0, 100.0, 100.0, 1e-3
KmS, KmP, Vf, Vr = (km1 + k2)/k1, (km1 + k2)/km2, k2*ET, km1*ET
print(f'P5: k1k2/(k-1k-2) = {k1*k2/(km1*km2):.3f} = Vf KmP/(Vr KmS) = {Vf*KmP/(Vr*KmS):.3f}')
# P6: fumarase, dG0' = -3.8 kJ/mol
Keq = np.exp(3.8/RT25); Vf, KmS, KmP = 100.0, 5.0, 25.0
print(f'P6: Keq = {Keq:.2f}; Vr = Vf KmP/(Keq KmS) = {Vf*KmP/(Keq*KmS):.0f} uM/s')
# P7: random-order enzyme with one product: (1) E+A, (2) EA+B, (3) E+B, (4) EB+A, (5) EAB -> E+P
kf = np.array([10.0, 5.0, 2.0, 10.0, 50.0]); kb = np.array([20.0, 5.0, 8.0])
K = kf[:3]/kb; K4 = K[0]*K[1]/K[2]; km4 = kf[3]/K4; Keq = 100.0; K5 = Keq/(K[0]*K[1]); km5 = kf[4]/K5
print(f'P7: K1 = {K[0]:g}, K2 = {K[1]:g}, K3 = {K[2]:g} uM^-1; 5 - 4 + 1 = 2 loops; Wegscheider: K4 = {K4:g} uM^-1, '
      f'k-4 = {km4:g} s^-1; Haldane: K5 = {K5:g} uM, k-5 = {km5:g} uM^-1 s^-1')
K4w = kf[3]/10.0
print(f'    with k-4 = 10: empty route K1K2/(K3K4) = {K[0]*K[1]/(K[2]*K4w):g}; Keq via EA = {K[0]*K[1]*K5:g}, '
      f'via EB = {K[2]*K4w*K5:g} uM^-1')
# P8: cellular drive, [ATP] = 3.0, [ADP] = 0.30, [Pi] = 3.0 mM, 37 degC
Q = 0.30e-3*3.0e-3/3.0e-3; dG = -30.5 + RT37*np.log(Q)
print(f'P8: Q = {Q:.2g} M; dG = {dG:.1f} kJ/mol; ln Gamma = {-dG/RT37:.1f}; Gamma = {np.exp(-dG/RT37):.2g}')
# P9: diagnosing an upper-glycolysis model (erythrocyte cofactors, 37 degC)
ATP, ADP, Pi = 1.85e-3, 0.14e-3, 1.0e-3
KPFK = np.exp(14.2/RT37)*ATP/ADP; KFBP = np.exp(16.3/RT37)/Pi
print(f"P9: loop product 3.25e3 x 5.6e6 = {3.25e3*5.6e6:.2g}, required {np.exp(30.5/RT37)*ATP/(ADP*Pi):.2g}; "
      f"textbook K'_PFK = {KPFK:.3g}, K'_FBPase = {KFBP:.2g}")
# P10: liver-like concentrations (illustrative), 37 degC
Glc, G6P, ATP, ADP, Pi = 8.0e-3, 0.20e-3, 3.0e-3, 0.30e-3, 3.0e-3
KHK = np.exp(16.7/RT37)*ATP/ADP; tG6 = Pi/np.exp(13.8/RT37); r = G6P/Glc
dH = RT37*np.log(r/KHK); dP = RT37*np.log(tG6/r); dATP = -30.5 + RT37*np.log(ADP*Pi/ATP)
print(f'P10: HK stops at {KHK:.2g}, G6Pase stops at {tG6:.2g}, cell {r:.3f}; dG_HK = {dH:.1f}, dG_G6Pase = {dP:.1f}, '
      f'sum = {dH + dP:.1f}, dG_ATP = {dATP:.1f} kJ/mol; Gamma = {KHK/tG6:.2g}')
