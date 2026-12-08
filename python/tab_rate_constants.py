"""tab_rate_constants.py -- Main text, Table 1: rate, rate constant and equilibrium constant for step 1
(A <-> B) of the consistent triangle (Section 2), total concentration 1 mM.
One-way rates at the start (pure A) and at equilibrium, without and with a catalyst that doubles k1 and k-1.
MATLAB twin: matlab/tab_rate_constants.m"""
import numpy as np

cT = 1.0                                                          # mM
for f in (1, 2):                                                  # catalyst factor on step 1
    k1, km1, k2, km2, k3, km3 = 2.0*f, 1.0*f, 3.0, 1.0, 1.0, 6.0  # s^-1
    W = np.array([[-(k1+km3), km1, k3], [k1, -(km1+k2), km2], [km3, k2, -(k3+km2)]])
    x = np.linalg.solve(np.vstack([W[:2], np.ones(3)]), [0, 0, cT])   # equilibrium, [A]+[B]+[C] = cT
    print(f'Step 1, catalyst factor {f}: k1 = {k1:g}, k-1 = {km1:g} s^-1, K1 = k1/k-1 = {k1/km1:g}')
    print(f'   start (pure A): v+ = k1[A] = {k1*cT:.3f}, v- = k-1[B] = {0:.3f} mM/s')
    print(f'   equilibrium: [A] = {x[0]:.3f}, [B] = {x[1]:.3f} mM, [B]/[A] = {x[1]/x[0]:.3f}; '
          f'v+ = {k1*x[0]:.3f}, v- = {km1*x[1]:.3f} mM/s')
