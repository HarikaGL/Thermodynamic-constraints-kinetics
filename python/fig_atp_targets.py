"""fig_atp_targets.py -- SI Section S7.2, Figure S3: why both directions of the hexokinase/glucose-6-phosphatase loop
run downhill. Each enzyme has its own equilibrium point for [G6P]/[Glc] (cofactors absorbed).
(a) erythrocyte concentrations, 37 degC: the two points are Gamma = 1.8e9 apart and the cell lies between them;
(b) ATP, ADP and Pi at equilibrium: the two points coincide (Gamma = 1).
Writes output/python/figures/fig_atp_targets.pdf (used in the SI).  MATLAB twin: matlab/fig_atp_targets.m"""
import numpy as np
import matplotlib.pyplot as plt
from common import BLUE, ORANGE, GRAY, INK, RT37, label, save_figure


c = dict(Glc=5.0e-3, G6P=0.083e-3, ATP=1.85e-3, ADP=0.14e-3, Pi=1.0e-3)          # M
K_HK, K_G6, K_ATP = np.exp(16.7/RT37), np.exp(13.8/RT37), np.exp(30.5/RT37)
r = c['G6P']/c['Glc']
def sci(x):
    e = int(np.floor(np.log10(x))); return f'{x/10**e:.1f}$\\times10^{{{e}}}$'
m = lambda v: f'{v:.1f}'.replace('-', '\u2212')
fig, axs = plt.subplots(2, 1, figsize=(6.6, 3.9), constrained_layout=True)
for ax, (atp_ratio, ttl) in zip(axs, [(c['ATP']/c['ADP'], 'a  cell: [ATP]/[ADP] = 13, [P$_i$] = 1 mM ($\\Gamma = 1.8\\times10^{9}$)'),
                                      (c['Pi']/K_ATP, 'b  ATP, ADP and P$_i$ at equilibrium ($\\Gamma$ = 1)')]):
    tHK = K_HK*atp_ratio                    # [G6P]/[Glc] at which hexokinase stops
    tG6 = c['Pi']/K_G6                      # [G6P]/[Glc] at which glucose-6-phosphatase stops
    ax.set_xlim(-7.5, 5.2); ax.set_ylim(-1.25, 1.6)
    ax.axhline(0, color=GRAY, lw=0.8)
    ax.set_yticks([])
    ax.set_xlabel(r'$\log_{10}$ ([G6P]/[Glc])')
    ax.plot(np.log10(tHK), 0, 'o', ms=8, color=BLUE, zorder=3)
    ax.plot(np.log10(tG6), 0, 's', ms=7, mfc='none', mec=ORANGE, mew=1.6, zorder=4)
    ax.plot(np.log10(r), 0, 'v', ms=8, color=INK, zorder=5)
    ax.text(np.log10(r), 0.3, f'cell: {r:.3f}', ha='center', fontsize=7.5)
    if abs(np.log10(tHK) - np.log10(tG6)) > 1:
        ax.text(np.log10(tHK), 0.35, 'hexokinase stops\n' + sci(tHK), ha='center', fontsize=7.5, color=BLUE)
        ax.text(np.log10(tG6), 0.35, 'glucose-6-phosphatase stops\n' + sci(tG6), ha='center', fontsize=7.5, color=ORANGE)
        dH = RT37*np.log(r/tHK); dG = RT37*np.log((1/r)/(1/tG6))
        y = -0.42
        ax.annotate('', xy=(np.log10(r) + 2.4, y), xytext=(np.log10(r) + 0.12, y), arrowprops=dict(arrowstyle='-|>', color=BLUE, lw=1.6))
        ax.text(np.log10(r) + 1.25, -0.82, 'hexokinase\n$\\Delta G$ = ' + m(dH) + ' kJ mol$^{-1}$', ha='center', va='center', fontsize=7.5, color=BLUE)
        ax.annotate('', xy=(np.log10(r) - 2.4, y), xytext=(np.log10(r) - 0.12, y), arrowprops=dict(arrowstyle='-|>', color=ORANGE, lw=1.6))
        ax.text(np.log10(r) - 1.25, -0.82, 'glucose-6-phosphatase\n$\\Delta G$ = ' + m(dG) + ' kJ mol$^{-1}$', ha='center', va='center', fontsize=7.5, color=ORANGE)
        ax.annotate('', xy=(np.log10(tHK), 1.15), xytext=(np.log10(tG6), 1.15), arrowprops=dict(arrowstyle='<->', color=GRAY, lw=1))
        ax.text((np.log10(tHK) + np.log10(tG6))/2, 1.25, 'ratio of the two stopping points = $\\Gamma$ = ' + sci(tHK/tG6), ha='center', fontsize=7.5, color=GRAY)
    else:
        ax.text(np.log10(tHK), 0.35, 'both enzymes stop at ' + sci(tHK), ha='center', fontsize=7.5, color=INK)
        ax.annotate('', xy=(np.log10(tHK) + 0.15, -0.42), xytext=(np.log10(r) - 0.15, -0.42),
                    arrowprops=dict(arrowstyle='-|>', color=ORANGE, lw=1.6))
        ax.text((np.log10(tHK) + np.log10(r))/2, -0.82, 'only the phosphatase is downhill;\nhexokinase would run backward',
                ha='center', va='center', fontsize=7.5, color=ORANGE)
    label(ax, ttl)
print(f'fig_atp_targets: K_HK = {K_HK:.0f}, K_G6Pase = {K_G6:.0f} M, K_ATP = {K_ATP:.3g} M (37 C)')
save_figure(fig, 'fig_atp_targets')
