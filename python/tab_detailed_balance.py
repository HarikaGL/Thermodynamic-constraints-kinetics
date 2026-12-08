"""tab_detailed_balance.py -- Main text, Table 2 and eqs 8-9 (SI Table S3): the triangle at its steady state.
For k-3 = 6 s^-1 (Gamma = 1) and k-3 = 3 s^-1 (Gamma = 2): steady-state fractions, forward and reverse rate of each
step, the King-Altman sums (Sigma), the one-way cycle fluxes J+ and J-, global balance of A, and whether one state can
balance all three steps.  MATLAB twin: matlab/tab_detailed_balance.m"""
import numpy as np

k1, km1, k2, km2, k3 = 2.0, 1.0, 3.0, 1.0, 1.0
print('Table: detailed balance vs Wegscheider (rates in s^-1 per unit total concentration)')
for km3 in (6.0, 3.0):
    W = np.array([[-(k1+km3), km1, k3], [k1, -(km1+k2), km2], [km3, k2, -(k3+km2)]])
    A, B, C = np.linalg.solve(np.vstack([W[:2], np.ones(3)]), [0, 0, 1])
    print(f' k-3 = {km3:g}: fractions {A:.3f} {B:.3f} {C:.3f}; Gamma = {k1*k2*k3/(km1*km2*km3):g}')
    net = np.abs([k1*A-km1*B, k2*B-km2*C, k3*C-km3*A])
    print(f'   A<->B {k1*A:.3f} / {km1*B:.3f}   B<->C {k2*B:.3f} / {km2*C:.3f}   C<->A {k3*C:.3f} / {km3*A:.3f}   '
          f'(net {net[0]:.3f} {net[1]:.3f} {net[2]:.3f})')
    nA = k2*k3 + km1*k3 + km1*km2; nB = k3*k1 + km2*k1 + km2*km3; nC = k1*k2 + km3*k2 + km3*km1
    D = nA + nB + nC                                                # Sigma: sum of the King-Altman products
    print(f'   Sigma = {nA:g} + {nB:g} + {nC:g} = {D:g} s^-2; [A],[B],[C] = {nA/D:.3f} {nB/D:.3f} {nC/D:.3f} (King-Altman)')
    print(f'   cycle balance: J+ = {k1*k2*k3/D:.3f}, J- = {km1*km2*km3/D:.3f} (per unit total conc.); '
          f'k1k2k3 = {k1*k2*k3:g}, k-1k-2k-3 = {km1*km2*km3:g} s^-3')
    print(f'   global balance of A: removed {(k1+km3)*A:.3f}, formed {km1*B + k3*C:.3f}')
    K1, K2, K3 = k1/km1, k2/km2, k3/km3                             # balance steps 1 and 2, then test step 3
    msg = 'step 3 balanced automatically' if abs(1/(K1*K2) - K3) < 1e-12 else 'no state balances all three steps'
    print(f'   steps 1,2 balanced => [A]/[C] = {1/(K1*K2):.4f}; step 3 needs [A]/[C] = K3 = {K3:.4f} -> {msg}')
