"""fig_triangle.py -- Main text Figure 3: the triangle A <-> B <-> C <-> A started from pure A.
(a) rate constants obeying Wegscheider's condition relax to equilibrium; (b) with k-3 halved (Gamma = 2) the
concentrations become constant, but (c) a net flux J = 0.100 s^-1 keeps circulating.
Writes output/python/figures/fig_triangle.pdf (used in the article).  MATLAB twin: matlab/fig_triangle.m"""
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from common import BLUE, ORANGE, GREEN, GRAY, label, save_figure


k1, km1, k2, km2, k3 = 2.0, 1.0, 3.0, 1.0, 1.0
fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.2), constrained_layout=True)
for ax, km3, ttl in [(axs[0], 6.0, r'a  consistent, $k_{-3}=6$ s$^{-1}$ ($\Gamma=1$)'), (axs[1], 3.0, r'b  inconsistent, $k_{-3}=3$ s$^{-1}$ ($\Gamma=2$)')]:
    f = lambda t, x: [-(k1*x[0]-km1*x[1]) + (k3*x[2]-km3*x[0]), (k1*x[0]-km1*x[1]) - (k2*x[1]-km2*x[2]), (k2*x[1]-km2*x[2]) - (k3*x[2]-km3*x[0])]
    s = solve_ivp(f, (0, 3), [1, 0, 0], dense_output=True, rtol=1e-10)
    t = np.linspace(0, 3, 300); y = s.sol(t)
    for yy, c, n in zip(y, [BLUE, ORANGE, GREEN], 'ABC'): ax.plot(t, yy, color=c, label=n)
    ax.set_xlabel('time (s)'); ax.set_ylabel('fraction'); ax.set_ylim(0, 1.02); label(ax, ttl)
    if km3 == 6.0: ax.legend(frameon=False, loc='center right')
    J = k1*y[0]-km1*y[1]
    axs[2].plot(t, J, color=BLUE if km3 == 6.0 else ORANGE, label=r'$\Gamma=1$' if km3 == 6.0 else r'$\Gamma=2$')
axs[2].axhline(0.1, color=GRAY, ls=':', lw=0.8); axs[2].text(2.95, 0.12, r'$J=0.100$ s$^{-1}$', ha='right', fontsize=7, color=GRAY)
axs[2].set_ylim(-0.05, 1.0); axs[2].set_xlabel('time (s)'); axs[2].set_ylabel(r'net rate $v_1$ (s$^{-1}$)'); axs[2].legend(frameon=False)
label(axs[2], 'c  net rate around the loop')
save_figure(fig, 'fig_triangle')
