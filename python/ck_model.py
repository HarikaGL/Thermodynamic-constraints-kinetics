"""ck_model.py -- creatine kinase (Morrison & James, Biochem. J. 1965, 97, 37-52; pH 8.0, 30 degC, free Mg2+ 1 mM)
(helper module for tab_ck.py and fig_ck.py; SI Section S7.3).
Rapid-equilibrium random mechanism with two dead-end complexes. A = MgADP-, B = phosphocreatine, P = creatine,
Q = MgATP2-. Dissociation constants in mM. Forward direction of each step: binding (1-4, 10-13), conversion
E.A.B -> E.P.Q (5), release (6-9). Equilibrium constant of a step in its forward direction: 1/Kd for binding,
Kd for release, V1/V2 for step 5.  MATLAB twin: matlab/ck_model.m"""
import numpy as np

STATES = ['E', 'EA', 'EB', 'EAB', 'EPQ', 'EP', 'EQ', 'EAP', 'EBQ']
KD = {'Kia': 0.17, 'Kb': 2.9, 'Kib': 8.6, 'Ka': 0.05, 'Kq': 0.48, 'Kip': 15.6, 'Kp': 6.1, 'Kiq': 1.2,   # their Table 2
      'KIp': 8.0, 'KIa': 0.12, 'KIq': 2.79, 'KIb': 20.6}                                              # Table 6, text, Table 5
SE = {'Kia': 0.02, 'Kb': 0.3, 'Kib': 1.3, 'Ka': 0.01, 'Kq': 0.10, 'Kip': 4.9, 'Kp': 1.0, 'Kiq': 0.3,
      'KIa': 0.12 * 0.34 / 0.63, 'KIp': np.std([7.3, 9.8, 6.4], ddof=1) / np.sqrt(3)}
V1, V2, sV1, sV2 = 0.204, 0.111, 0.005, 0.006       # V1: A + B -> P + Q, V2: P + Q -> A + B
H = 1e-8                                             # [H+] at pH 8.0 (M)
KEQ_MEAS = 3.0e-10                                   # Kuby & Noltmann, from equilibrium concentrations (M)
STEPS = {1: ('E', 'EA', 'bind', 'Kia'), 2: ('EA', 'EAB', 'bind', 'Kb'), 3: ('E', 'EB', 'bind', 'Kib'),
         4: ('EB', 'EAB', 'bind', 'Ka'), 5: ('EAB', 'EPQ', 'cat', None), 6: ('EPQ', 'EP', 'rel', 'Kq'),
         7: ('EP', 'E', 'rel', 'Kip'), 8: ('EPQ', 'EQ', 'rel', 'Kp'), 9: ('EQ', 'E', 'rel', 'Kiq'),
         10: ('EA', 'EAP', 'bind', 'KIp'), 11: ('EP', 'EAP', 'bind', 'KIa'), 12: ('EB', 'EBQ', 'bind', 'KIq'),
         13: ('EQ', 'EBQ', 'bind', 'KIb')}
LOOPS = [('L1', [3, 4, -2, -1]), ('L2', [6, 7, -9, -8]), ('L3', [-7, 11, -10, -1]), ('L4', [3, 12, -13, 9])]
ROUTES = [('R1', [-7, -6, -5, -2, -1]), ('R2', [-9, -8, -5, -2, -1]), ('R3', [-7, -6, -5, -4, -3]),
          ('R4', [-9, -8, -5, -4, -3])]


def kstep(n, kd=KD):
    """Equilibrium constant of step n in its forward direction."""
    _, _, kind, sym = STEPS[n]
    if kind == 'cat':
        return V1 / V2
    return 1.0 / kd[sym] if kind == 'bind' else kd[sym]


def prod(path, kd=KD):
    """Product of step equilibrium constants along a signed path (negative entry: step run in reverse)."""
    p = 1.0
    for s in path:
        p *= kstep(abs(s), kd) if s > 0 else 1.0 / kstep(abs(s), kd)
    return p
