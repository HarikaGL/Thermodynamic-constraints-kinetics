"""tab_substrate_cycle.py -- SI Section S5.2, Table S8: steady state of the substrate cycle X <-> Y (kinase and
phosphatase, Haldane-consistent rate laws, K_k = K_p = sqrt(Gamma)) for different activity ratios.
XT = 1 mM, Km = 0.05 mM, KP = 5 mM, Vp = 1 mM/s.  MATLAB twin: matlab/tab_substrate_cycle.m"""
import numpy as np
from scipy.optimize import brentq

Xt, Km, KP, Vp = 1.0, 0.05, 5.0, 1.0
print('Table: substrate cycle')
for lnG in (0.0, 21.3):
    Kk = Kp = np.exp(lnG/2)
    for r in (0.5, 0.9, 1.0, 1.1, 2.0):
        Vk = r*Vp
        vk = lambda X, Y: Vk/Km*(X - Y/Kk)/(1 + X/Km + Y/KP)
        vp = lambda X, Y: Vp/Km*(Y - X/Kp)/(1 + Y/Km + X/KP)
        Y = brentq(lambda Y: vk(Xt - Y, Y) - vp(Xt - Y, Y), 1e-14, Xt - 1e-14, xtol=1e-15)
        J = vk(Xt - Y, Y)
        J = 0.0 if abs(J) < 1e-12 else J                            # no circulation at Gamma = 1 (round-off)
        print(f'  ln Gamma = {lnG:4.1f}  Vk/Vp = {r:.1f}  [Y]/XT = {Y/Xt:.3f}  cycle flux = {J:.2f} mM/s')
