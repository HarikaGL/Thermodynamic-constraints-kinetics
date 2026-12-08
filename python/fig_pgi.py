"""fig_pgi.py -- SI Section S7.1: the Haldane relation for phosphoglucose isomerase.
(a) reversible Michaelis-Menten rate at 1 mM G6P with a consistent and an inconsistent K_mP; (b) relaxation from
1 mM G6P to 0.333 mM F6P (consistent) or 0.143 mM F6P (inconsistent K_mP = 1.0 mM).
Writes output/python/figures/fig_pgi.pdf.  MATLAB twin: matlab/fig_pgi.m"""
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from common import BLUE, ORANGE, GRAY, label, save_figure


Keq = 0.50; k1, km1, k2 = 100.0, 200.0, 100.0; km2 = k1*k2/(km1*Keq); ET = 1e-3
KmS = (km1+k2)/k1; KmP = (km1+k2)/km2; Vf, Vr = k2*ET, km1*ET
v = lambda S, P, KmP_: (Vf*S/KmS - Vr*P/KmP_)/(1 + S/KmS + P/KmP_)
fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.5), constrained_layout=True)
P = np.linspace(0, 1.5, 200)
axs[0].plot(P, v(1.0, P, KmP), color=BLUE, label=r'$K_{mP}=3.0$ mM (consistent)')
axs[0].plot(P, v(1.0, P, 1.0), color=ORANGE, ls='--', label=r'$K_{mP}=1.0$ mM (inconsistent)')
axs[0].axhline(0, color=GRAY, lw=0.6); axs[0].axvline(0.5, color=GRAY, lw=0.6, ls=':')
axs[0].text(0.52, 0.022, r'[F6P] = $K_{eq}\,$[G6P]', fontsize=7, color=GRAY)
axs[0].set_xlabel('[F6P] (mM), [G6P] = 1 mM'); axs[0].set_ylabel(r'$v$ (mM s$^{-1}$)'); axs[0].legend(frameon=False, loc='lower left')
label(axs[0], 'a  rate law')
for KmP_, c, ls in [(KmP, BLUE, '-'), (1.0, ORANGE, '--')]:
    s = solve_ivp(lambda t, x: [-v(x[0], x[1], KmP_), v(x[0], x[1], KmP_)], (0, 150), [1.0, 0.0], dense_output=True, rtol=1e-10)
    t = np.linspace(0, 150, 300); y = s.sol(t)
    axs[1].plot(t, y[1], color=c, ls=ls)
axs[1].text(150, 0.345, '0.333 mM (correct)', ha='right', fontsize=7, color=BLUE)
axs[1].text(150, 0.115, '0.143 mM (wrong equilibrium)', ha='right', fontsize=7, color=ORANGE)
axs[1].set_xlabel('time (s)'); axs[1].set_ylabel('[F6P] (mM)'); label(axs[1], 'b  relaxation from 1 mM G6P')
save_figure(fig, 'fig_pgi')
