"""cycle_flux_check.py -- SI Section S3: one-way cycle fluxes J+ and J- of the triangle A <-> B <-> C <-> A, three ways
(per unit total concentration C_T):
  1. King-Altman: J+ = k1k2k3/D, J- = k-1k-2k-3/D;
  2. excursions:  J+ = k1[A] q_B, J- = k-3[A] r_C, with q_B = k2k3/D_A and r_C = k-1k-2/D_A;
  3. a stochastic (Gillespie) simulation of one molecule that counts completed forward and backward turns.
The simulation uses the Mersenne Twister with seed 1 (numpy RandomState(1), the same generator and seeding as MATLAB's
rng(1, 'twister')) and draws the uniform numbers in the same order, so MATLAB and Python give identical simulated values.
MATLAB twin: matlab/cycle_flux_check.m"""
import numpy as np


def king_altman(k1, km1, k2, km2, k3, km3):
    DA = k2*k3 + km1*k3 + km1*km2
    DB = k3*k1 + km2*k1 + km2*km3
    DC = k1*k2 + km3*k2 + km3*km1
    return DA, DB, DC, DA + DB + DC


def simulate_turns(k, T=2e5, seed=1):
    """Gillespie walk of one molecule; a turn is counted when the net winding reaches +3 or -3 steps."""
    k1, km1, k2, km2, k3, km3 = k
    out = {0: [(1, k1, +1), (2, km3, -1)],    # from A: to B (forward), to C (backward)
           1: [(2, k2, +1), (0, km1, -1)],    # from B
           2: [(0, k3, +1), (1, km2, -1)]}    # from C
    rng = np.random.RandomState(seed)             # MT19937, same stream as MATLAB rng(seed, 'twister'); rand
    u, j = rng.random_sample(2**20), 0            # uniforms drawn in blocks; the order of use is that of MATLAB's rand calls
    s, t, w, fwd, bwd = 0, 0.0, 0, 0, 0
    while t < T:
        if j + 2 > u.size:
            u, j = np.concatenate([u[j:], rng.random_sample(2**20)]), 0
        moves = out[s]
        tot = moves[0][1] + moves[1][1]
        t = t - np.log(u[j])/tot                  # waiting time, exponential with rate tot
        nxt, _, d = moves[0] if u[j + 1]*tot < moves[0][1] else moves[1]
        j += 2
        w += d
        s = nxt
        if w == 3:
            fwd, w = fwd + 1, 0
        elif w == -3:
            bwd, w = bwd + 1, 0
    return fwd/T, bwd/T


for label, km3 in [('consistent (k-3 = 6 s^-1)', 6.0), ('inconsistent (k-3 = 3 s^-1)', 3.0)]:
    k = (2.0, 1.0, 3.0, 1.0, 1.0, km3)               # k1, k-1, k2, k-2, k3, k-3 (s^-1), main text Section 2
    k1, km1, k2, km2, k3, km3 = k
    DA, DB, DC, D = king_altman(*k)
    A = DA/D                                         # [A]/C_T
    qB, rC = k2*k3/DA, km1*km2/DA
    sim_p, sim_m = simulate_turns(k)
    print(f'{label}: D = {D:g} s^-2')
    print(f'  King-Altman  J+ = {k1*k2*k3/D:.4f}  J- = {km1*km2*km3/D:.4f} s^-1')
    print(f'  excursions   J+ = k1[A]qB = {k1*A*qB:.4f}  J- = k-3[A]rC = {km3*A*rC:.4f} s^-1  (qB = {qB:.3f}, rC = {rC:.3f})')
    print(f'  simulation   J+ = {sim_p:.4f}  J- = {sim_m:.4f} s^-1  (one molecule, 2e5 s, seed 1)')
