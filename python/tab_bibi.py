"""tab_bibi.py -- Main text Section 5.1, Tables 4 and 5: the five-step consistency test on a random-order
two-substrate enzyme A + B <=> P + Q (7 enzyme states, 9 reversible steps; illustrative constants, K_eq = 60).
Prints the rate-constant table, the loop and route table and the single-constant repairs of loop L1.
MATLAB twin: matlab/tab_bibi.m"""
import numpy as np
from bibi_model import KF, KB, SD_F, SD_B, KEQ, L1, L2, ROUTES, prod, incidence, rate
from common import bracket

Keq = KEQ
x = 100*np.sqrt(Keq)/(1 + np.sqrt(Keq))                            # equilibrium from 100 uM A and B
print(f'K_eq = {Keq:g}: from 100 uM A and B, equilibrium [A] = [B] = {100 - x:.1f} uM, [P] = [Q] = {x:.1f} uM; '
      f'dG0 = {-2.479*np.log(Keq):.1f} kJ/mol (25 C)')
N = incidence(); n, m = N.shape; r = np.linalg.matrix_rank(N)
print(f'Random-order enzyme: states {n}, steps {m}, rank N = {r}, independent loops = {m - r}')
print('  Table 4 (rate constants): K = kf/kb')
for j in range(m):
    print(f'    step {j+1}: {KF[j]:g} +/- {SD_F[j]:g}, {KB[j]:g} +/- {SD_B[j]:g}, K = {KF[j]/KB[j]:.3g}')
print(f'  empty routes: L1 = {prod(KF, KB, L1):.3f}, L2 = {prod(KF, KB, L2):.3f}')
Ks = KF/KB
print(f'  partial products: K1K2 = {Ks[0]*Ks[1]:.3f}, K3K4 = {Ks[2]*Ks[3]:.3f} uM^-2, K5 = {Ks[4]:.1f}, '
      f'K6K7 = {Ks[5]*Ks[6]:g}, K8K9 = {Ks[7]*Ks[8]:g} uM^2')
for name, R in ROUTES:
    print(f'  catalytic route {name:<26s} {bracket(R)}: Pi = {prod(KF, KB, R):.1f}, Pi/Keq = {prod(KF, KB, R)/Keq:.2f}')
f = prod(KF, KB, L1); sg = [1, 1, -1, -1]                          # sign of step j in L1
conc = [dict(A=1000, B=1000, P=0, Q=0), dict(A=10, B=10, P=0, Q=0), dict(A=10, B=10, P=0, Q=50)]   # uM
print('  rates (s^-1) of reported constants: ' + ''.join(f'{rate(KF, KB, q):.2f} ' for q in conc))
print('  Table (repairs of L1): constant, new value, SD distance, L1, Pi/Keq of the four routes, '
      'rates at saturation / 10 uM / 10 uM + 50 uM Q')
for j in range(4):
    for dirn in (1, 2):
        a, b = KF.copy(), KB.copy()
        if dirn == 1:
            a[j] *= f**(-sg[j]); old, new, sd, nm = KF[j], a[j], SD_F[j], f'k{j+1}'
        else:
            b[j] *= f**(sg[j]); old, new, sd, nm = KB[j], b[j], SD_B[j], f'k-{j+1}'
        routes = ''.join(f'{prod(a, b, R)/Keq:.2f} ' for _, R in ROUTES)
        rates = ''.join(f'{rate(a, b, q):.2f} ' for q in conc)
        print(f'    {nm:<4s} {old:6.3g} -> {new:6.3g} ({abs(new - old)/sd:4.1f} SD)  L1 = {prod(a, b, L1):.3f}  '
              f'Pi/Keq = {routes}  rates = {rates}')
