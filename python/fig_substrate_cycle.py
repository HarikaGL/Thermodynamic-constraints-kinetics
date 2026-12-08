"""fig_substrate_cycle.py -- SI Section S5.2, Figure S2: a substrate cycle (kinase and phosphatase) written with
Haldane-consistent rate laws. (a) steady-state fraction phosphorylated against the kinase/phosphatase activity ratio;
(b) cycle flux = rate of ATP hydrolysis.  Writes output/python/figures/fig_substrate_cycle.pdf (used in the SI).
MATLAB twin: matlab/fig_substrate_cycle.m"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter, NullLocator
from scipy.optimize import brentq
from common import BLUE, GREEN, GRAY, ORANGE, label, save_figure


Xt, Km, KP, Vp = 1.0, 0.05, 5.0, 1.0
def cyc(r, lnG):
    Kk = Kp = np.exp(lnG/2); Vk = r*Vp
    vk = lambda X, Y: Vk/Km*(X - Y/Kk)/(1 + X/Km + Y/KP)
    vp = lambda X, Y: Vp/Km*(Y - X/Kp)/(1 + Y/Km + X/KP)
    Y = brentq(lambda Y: vk(Xt-Y, Y) - vp(Xt-Y, Y), 1e-14, Xt-1e-14, xtol=1e-15)
    return Y/Xt, vk(Xt-Y, Y)
rs = np.logspace(np.log10(0.2), np.log10(5), 200)
fig, axs = plt.subplots(1, 2, figsize=(6.4, 2.4), constrained_layout=True)
for lnG, col, lab in [(0.0, GRAY, r'$\Gamma=1$'), (4.0, GREEN, r'$\ln\Gamma=4$'), (8.0, BLUE, r'$\ln\Gamma=8$'), (21.3, ORANGE, r'$\Gamma=1.8\times10^{9}$')]:
    out = np.array([cyc(r, lnG) for r in rs])
    axs[0].plot(rs, out[:, 0], color=col, label=lab); axs[1].plot(rs, out[:, 1], color=col)
for ax in axs:
    ax.set_xscale('log'); ax.set_xlabel(r'$V_k/V_p$')
    ax.xaxis.set_major_locator(FixedLocator([0.2, 0.5, 1, 2, 5])); ax.xaxis.set_major_formatter(FixedFormatter(['0.2', '0.5', '1', '2', '5'])); ax.xaxis.set_minor_locator(NullLocator())
axs[0].set_ylabel(r'$[Y]/X_T$'); axs[0].legend(frameon=False, loc='upper left'); label(axs[0], 'a  steady state')
axs[1].set_ylabel(r'cycle flux (mM s$^{-1}$)'); label(axs[1], 'b  cycle flux = ATP turnover')
save_figure(fig, 'fig_substrate_cycle')
