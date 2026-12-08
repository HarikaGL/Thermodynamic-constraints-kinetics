"""fig_aco2.py -- Main text Figure 9: human aconitase (ACO2) in the open citric acid cycle; all three rules.
(a) sealed flask, 500 uM citrate and 10 uM enzyme: free C, A, I relax to Krebs's 90.9 : 2.9 : 6.2 (detailed balance);
(b) open circuit (citrate supplied at 5 uM/s; IDH and export): net flux of each elementary step; most citrate reaches
    isocitrate through FREE cis-aconitate (release in step 6, rebinding in step -7), less through the flip (step 3);
(c) Haldane test on the raw data of Mansilla et al. (2023, Fig. 1): rate of cis-aconitate use with 20 nM enzyme,
    their fit, and the curve with the specificity constant that detailed balance requires;
(d) one wrong constant, sealed: Haldane violated (Kd of A 5x smaller in both orientations) -> the flux through the flip
    dies away but the equilibrium is wrong; Wegscheider violated (citrate orientation only) -> perpetual circulation.
Model in aco2_mechanism.py; raw data read by common.read_mansilla.
Writes output/python/figures/fig_aco2.pdf (used in the article).  MATLAB twin: matlab/fig_aco2.m"""
import numpy as np
import matplotlib.pyplot as plt
import aco2_mechanism as m
from common import BLUE, ORANGE, label, save_figure, read_mansilla

cC, cA, cI = '#1F4E79', '#7B3FA0', '#1B9E77'
k = m.kset(); y0 = m.y0_sealed()
fig, axs = plt.subplots(2, 2, figsize=(7.0, 5.4), constrained_layout=True)
ax = axs.ravel()
# (a) sealed flask
t = np.logspace(-3, 2, 400)
Y = m.simulate(k, y0, 100, t_eval=np.r_[0, t]).y[:, 1:]
ax[0].semilogx(t, Y[0]*1e3, c=cC, label='citrate')
ax[0].semilogx(t, 10*Y[1]*1e3, c=cA, label=r'$cis$-aconitate $\times$ 10')
ax[0].semilogx(t, 10*Y[2]*1e3, c=cI, label=r'isocitrate $\times$ 10')
ax[0].set_xlabel('time (s)'); ax[0].set_ylabel(r'free concentration ($\mu$M)')
ax[0].legend(frameon=False, loc='center left', bbox_to_anchor=(0.0, 0.55))
ax[0].text(1.0, 375, 'every step balanced', fontsize=7)
label(ax[0], 'a  sealed: 90.9 : 2.9 : 6.2')
# (b) open circuit
y = m.simulate(k, y0, 3e4, m.JCS, 0.2, m.KEXP).y[:, -1]
v = m.rates(k, y[3:], *y[:3])*1e3
lbl = ['1\nC in', '2\nC$\\to$A$_c$', '3\nflip', '4\nA$_i\\to$I', '5\nI out', '6\nA out', '7\nA out']
ax[1].bar(range(7), v, color=[BLUE if x >= 0 else ORANGE for x in v])
for i, x in enumerate(v):
    ax[1].text(i, x + (0.12 if x >= 0 else -0.6), f'{x:.2f}', ha='center', fontsize=7)
ax[1].axhline(0, c='k', lw=0.6); ax[1].set_xticks(range(7)); ax[1].set_xticklabels(lbl)
ax[1].set_ylabel(r'net step flux ($\mu$M s$^{-1}$)'); ax[1].set_ylim(-4.2, 5.2)
label(ax[1], 'b  open circuit: route via free A')
# (c) Haldane test on the raw data
sub, S_all, v_all = read_mansilla()
sel = np.array([s == 'cis-Aconitate' for s in sub]); S, vv = S_all[sel], v_all[sel]
ET_a = 0.020; req = m.haldane_test()['eA_required']; kcat = 23.8
ss = np.linspace(0, 52, 200)
ax[2].plot(S, vv, 'o', c=ORANGE, ms=3.5, label='measured (Mansilla et al. 2023, Fig. 1)')
ax[2].plot(ss, kcat*ET_a*ss/(7.9 + ss), c=ORANGE, lw=1.2, label=r'their fit: $K_m$ 7.9 $\mu$M, $k_{cat}/K_m$ 3000')
ax[2].plot(ss, kcat*ET_a*ss/(kcat/req*1e3 + ss), c=BLUE,
           label=f'Haldane-consistent: $k_{{cat}}/K_m$ {req:.0f} ($K_m$ {kcat/req*1e3:.1f} $\\mu$M)')
ax[2].set_xlabel(r'$cis$-aconitate ($\mu$M)'); ax[2].set_ylabel(r'rate of $cis$-aconitate use ($\mu$M s$^{-1}$)')
ax[2].set_ylim(0, 0.62); ax[2].legend(frameon=False, loc='upper left')
label(ax[2], 'c  Haldane test on the raw data')
# (d) one wrong constant, sealed
t = np.linspace(0, 20, 400)
for lab, mult, c in [(r'Haldane violated: $K_d$(A) 5$\times$ smaller, both orientations', dict(km6=5, km7=5), BLUE),
                     ('Wegscheider violated: citrate orientation only', dict(km6=5), ORANGE)]:
    kk = m.kset(mult=mult)
    Y = m.simulate(kk, y0, 20, t_eval=t).y
    flip = np.array([m.rates(kk, Y[3:, i], *Y[:3, i])[2] for i in range(len(t))])
    ax[3].plot(t, flip*1e3, c=c, label=lab)
ax[3].axhline(0, c='k', lw=0.5); ax[3].set_ylim(-1, 17.5)
ax[3].set_xlabel('time (s)'); ax[3].set_ylabel(r'net flip flux, step 3 ($\mu$M s$^{-1}$)')
ax[3].legend(frameon=False, loc='upper right')
ax[3].text(3, 5.0, r'sealed: 9.6 $\mu$M s$^{-1}$ circulates' + '\n' + r'E+A $\to$ E$\cdot$A$_c$ $\to$ E$\cdot$A$_i$ $\to$ E+A',
           fontsize=7, color=ORANGE)
ax[3].text(6, 1.6, 'sealed: comes to rest, but at\n' + r'$cis$-aconitate 0.6% (not 2.9%)', fontsize=7, color=BLUE)
label(ax[3], 'd  one wrong constant')
print(f'fig_aco2: open-circuit net step fluxes (uM/s) {" ".join(f"{x:.2f}" for x in v)}; required kcat/Km {req:.1f}')
save_figure(fig, 'fig_aco2')
