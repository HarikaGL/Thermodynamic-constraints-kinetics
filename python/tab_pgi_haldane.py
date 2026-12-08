"""tab_pgi_haldane.py -- Main text Section 3 (phosphoglucose isomerase example) and SI Table S11 / Section S7.1:
constants of the PGI example, one-way rates and Gamma = Keq[G6P]/[F6P], relaxation in a closed vessel, the effect of
one inconsistent Michaelis constant, and the "safe form" of the rate law.  MATLAB twin: matlab/tab_pgi_haldane.m"""
import numpy as np
from scipy.integrate import solve_ivp
from common import RT25

print(f'Keq from dG0 = +1.7 kJ/mol: {np.exp(-1.7/RT25):.3f} (0.50 is used)')
Keq, k1, km1, k2, ET = 0.50, 100.0, 200.0, 100.0, 1e-3            # mM^-1 s^-1, s^-1, s^-1, mM
km2 = k1*k2/(km1*Keq)
KmS, KmP, Vf, Vr = (km1 + k2)/k1, (km1 + k2)/km2, k2*ET, km1*ET
print(f'Table: k-2 = {km2:g} mM^-1 s^-1, KmS = {KmS:.1f} mM, KmP = {KmP:.1f} mM, Vf = {Vf:.2f}, Vr = {Vr:.2f} mM/s, '
      f'Haldane check {Vf*KmP/(Vr*KmS):.2f}')
vp = lambda S, P, KmP_: (Vf*S/KmS)/(1 + S/KmS + P/KmP_)           # forward one-way rate
vm = lambda S, P, KmP_: (Vr*P/KmP_)/(1 + S/KmS + P/KmP_)          # reverse one-way rate
for P in (0.0, 0.5, 1.0):
    gam = Keq/P if P > 0 else np.inf
    print(f'  [G6P] = 1, [F6P] = {P:.1f} mM: v = {vp(1, P, KmP) - vm(1, P, KmP):+.4f} mM/s, v+ = {vp(1, P, KmP):.4f}, '
          f'v- = {vm(1, P, KmP):.4f}, Gamma = {"Inf" if np.isinf(gam) else f"{gam:g}"}')
for KmP_ in (KmP, 1.0):
    Kimp = Vf*KmP_/(Vr*KmS)
    s = solve_ivp(lambda t, y: [-(vp(y[0], y[1], KmP_) - vm(y[0], y[1], KmP_)), vp(y[0], y[1], KmP_) - vm(y[0], y[1], KmP_)],
                  (0, 2000), [1.0, 0.0], method='RK45', rtol=1e-10, atol=1e-13)
    print(f'  KmP = {KmP_:.1f} mM: implied Keq = {Kimp:.4f}, closed vessel ends at G6P = {s.y[0, -1]:.3f}, '
          f'F6P = {s.y[1, -1]:.3f} mM (analytic F6P = {Kimp/(1 + Kimp):.3f})')
print(f'  loop of the wrong and a correct enzyme: Gamma = {(Vf*1.0/(Vr*KmS))/Keq:.3f}')
# "Why the safe form is safe": [G6P] = 1 mM, [F6P] = 0.3 mM, KmP wrongly entered as 1.0 mM
S, P = 1.0, 0.3; Q = P/S; dG = RT25*np.log(Q/Keq)
print(f'Safe form: Q = {Q:.2f}, Q/Keq = {Q/Keq:.2f}, dG = {dG:.2f} kJ/mol, driving factor 1 - Q/Keq = {1 - Q/Keq:.2f}')
D = lambda KmP_: 1 + S/KmS + P/KmP_
v_true = (Vf*S/KmS)*(1 - Q/Keq)/D(KmP)                             # correct constants
v_four = (Vf*S/KmS - Vr*P/1.0)/D(1.0)                              # four-parameter form, Vr kept, KmP = 1.0
v_safe = (Vf*S/KmS)*(1 - Q/Keq)/D(1.0)                             # safe form, KmP = 1.0
print(f'  correct: v+ = {(Vf*S/KmS)/D(KmP):.4f}, v = {v_true:+.4f} mM/s')
print(f'  four-parameter form, KmP = 1.0: implied Keq = {Vf*1.0/(Vr*KmS):.3f}, v = {v_four:+.4f} mM/s')
print(f'  safe form, KmP = 1.0: v+ = {(Vf*S/KmS)/D(1.0):.4f}, v = {v_safe:+.4f} mM/s ({100*v_safe/v_true:.0f}% of correct)')
# Initial rate from 1 mM G6P and the elementary k-2 implied by KmP = 1.0 mM
print(f'Initial rate at 1 mM G6P = {vp(1, 0, KmP):.4f} mM/s (same for both KmP values)')
km2_bad = (km1 + k2)/1.0; Kb = k1*k2/(km1*km2_bad)
print(f'  KmP = 1.0 mM implies k-2 = {km2_bad:g} mM^-1 s^-1 and k1k2/(k-1k-2) = {Kb:.4f}; '
      f'equilibrium G6P = {1/(1 + Kb):.3f}, F6P = {Kb/(1 + Kb):.3f} mM')
