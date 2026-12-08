"""bibi_model.py -- the random-order two-substrate enzyme A + B <=> P + Q of main text Section 5.1 (helper module).
7 enzyme states, 9 reversible steps (forward = binding of A and B, catalysis, release of P and Q).
Illustrative constants: association constants in uM^-1 s^-1, others in s^-1.  K_eq = [P][Q]/([A][B]) = 60.
Used by tab_bibi.py and fig_bibi.py.  MATLAB twin of rate(): matlab/bibi_rate.m"""
import numpy as np

STATES = ['E', 'EA', 'EB', 'EAB', 'EPQ', 'EP', 'EQ']
# step: (from, to, ligand bound in forward direction, ligand released in forward direction)
STEPS = [('E', 'EA', 'A', None),     # 1  E + A -> EA
         ('EA', 'EAB', 'B', None),   # 2  EA + B -> EAB
         ('E', 'EB', 'B', None),     # 3  E + B -> EB
         ('EB', 'EAB', 'A', None),   # 4  EB + A -> EAB
         ('EAB', 'EPQ', None, None), # 5  catalysis
         ('EPQ', 'EP', None, 'Q'),   # 6  EPQ -> EP + Q
         ('EP', 'E', None, 'P'),     # 7  EP -> E + P
         ('EPQ', 'EQ', None, 'P'),   # 8  EPQ -> EQ + P
         ('EQ', 'E', None, 'Q')]     # 9  EQ -> E + Q
KF = np.array([10., 10., 5., 10., 100., 200., 300., 100., 600.])   # reported forward constants
KB = np.array([100., 20., 250., 10., 50., 10., 10., 10., 10.])     # reported reverse constants (k-4 = 10; consistent 4)
SD_F = np.array([1., 2., 0.5, 2.5, 10., 20., 30., 10., 60.])       # illustrative standard deviations
SD_B = np.array([10., 4., 25., 3., 10., 1., 1., 1., 1.])
KEQ = 60.
L1 = [1, 2, -4, -3]          # empty route: order of substrate binding
L2 = [6, 7, -9, -8]          # empty route: order of product release
ROUTES = [('A first, Q released first', [1, 2, 5, 6, 7]), ('A first, P released first', [1, 2, 5, 8, 9]),
          ('B first, Q released first', [3, 4, 5, 6, 7]), ('B first, P released first', [3, 4, 5, 8, 9])]


def prod(kf, kb, route):
    """Product of K (step run forward) or 1/K (step run in reverse, negative entry) along a signed route."""
    p = 1.0
    for s in route:
        K = kf[abs(s) - 1] / kb[abs(s) - 1]
        p *= K if s > 0 else 1 / K
    return p


def incidence():
    """State-by-step incidence matrix (7 x 9)."""
    N = np.zeros((len(STATES), len(STEPS)))
    for j, (a, b, _, _) in enumerate(STEPS):
        N[STATES.index(a), j] -= 1
        N[STATES.index(b), j] += 1
    return N


def rate(kf, kb, c):
    """Steady-state rate per enzyme (s^-1) of the full mass-action scheme; c = dict(A, B, P, Q) in uM."""
    n = len(STATES)
    M = np.zeros((n, n))
    for j, (a, b, bind, rel) in enumerate(STEPS):
        ia, ib = STATES.index(a), STATES.index(b)
        f = kf[j] * (c[bind] if bind else 1.0)
        r = kb[j] * (c[rel] if rel else 1.0)
        M[ia, ia] -= f; M[ib, ia] += f; M[ib, ib] -= r; M[ia, ib] += r
    M[-1, :] = 1.0
    x = np.linalg.solve(M, np.r_[np.zeros(n - 1), 1.0])
    return kf[4] * x[3] - kb[4] * x[4]
