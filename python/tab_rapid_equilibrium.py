"""tab_rapid_equilibrium.py -- SI Section S4.2, Table S5: steady-state and rapid-equilibrium constants of the
three-step isomerase mechanism E + S <-> ES <-> EP <-> E + P (Keq = 0.50, k2 = 100 s^-1, ET = 1 uM).
"Exact" = steady state of the full mass-action scheme at [G6P] = 1 mM, [F6P] = 0.
MATLAB twin: matlab/tab_rapid_equilibrium.m"""
import numpy as np

rl = lambda p, S, P: (p[0]*S/p[2] - p[1]*P/p[3])/(1 + S/p[2] + P/p[3])   # p = [Vf Vr KmS KmP]
sets = [('fast binding', (1e4, 3e4, 3e4, 1e4)), ('slow binding', (10.0, 30.0, 30.0, 10.0))]   # k1 k-1 k3 k-3
k2, Keq, ET = 100.0, 0.5, 1e-3
print('Table: steady state (SS) versus rapid equilibrium (RE)')
for name, (k1, km1, k3, km3) in sets:
    km2 = k1*k2*k3/(km1*Keq*km3); D = k2 + km2 + k3
    ss = [k2*k3*ET/D, km1*km2*ET/D, (km1*km2 + km1*k3 + k2*k3)/(k1*D), (km1*km2 + km1*k3 + k2*k3)/(km3*D)]
    re = [k2*ET, km2*ET, km1/k1, k3/km3]
    x = np.linalg.solve(np.array([[-k1, km1, k3], [k1, -(km1 + k2), km2], [1.0, 1.0, 1.0]]), [0, 0, ET])
    vexact = k2*x[1] - km2*x[2]
    print(f'  {name}: k-2 = {km2:g} s^-1')
    for tag, p in (('SS', ss), ('RE', re)):
        print(f'    {tag}: Vf = {p[0]:.3g}, Vr = {p[1]:.3g} mM/s, KmS = {p[2]:.1f}, KmP = {p[3]:.1f} mM, '
              f'Haldane {p[0]*p[3]/(p[1]*p[2]):.3f}, v(F6P=0) = {rl(p, 1, 0):.3g}, v(F6P=0.5) = {rl(p, 1, 0.5):.1g}')
    print(f'    exact v(F6P=0) = {vexact:.3g} mM/s')
