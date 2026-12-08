"""tab_erythrocyte_dG.py -- Main text Box 1 and Section 4; SI Tables S7 and S12: free energies at the steady-state
concentrations of human erythrocytes (37 degC, 25 degC standard values), the cycle ratio of the hexokinase/
glucose-6-phosphatase loop and the equilibrium point of each enzyme.  dG = dG0' + RT ln Q, concentrations in M.
MATLAB twin: matlab/tab_erythrocyte_dG.m"""
import numpy as np
from common import RT25, RT37

c = dict(Glc=5.0, G6P=0.083, F6P=0.014, FBP=0.031, ATP=1.85, ADP=0.14, Pi=1.0)   # mM
m = lambda x: x*1e-3                                               # mM -> M
dG = lambda g0, Q: g0 + RT37*np.log(Q)
dGATP = dG(-30.5, m(c['ADP'])*m(c['Pi'])/m(c['ATP']))
print('Table: erythrocyte, 37 C')
print(f'  dG of ATP hydrolysis = {dGATP:.1f} kJ/mol; Gamma = {np.exp(-dGATP/RT37):.2g} (ln Gamma = {-dGATP/RT37:.1f})')
print(f"  dG hexokinase = {dG(-16.7, m(c['G6P'])*m(c['ADP'])/(m(c['Glc'])*m(c['ATP']))):.1f}, "
      f"glucose-6-phosphatase = {dG(-13.8, m(c['Glc'])*m(c['Pi'])/m(c['G6P'])):.1f} kJ/mol")
print(f"  dG phosphofructokinase-1 = {dG(-14.2, m(c['FBP'])*m(c['ADP'])/(m(c['F6P'])*m(c['ATP']))):.1f}, "
      f"fructose-1,6-bisphosphatase = {dG(-16.3, m(c['F6P'])*m(c['Pi'])/m(c['FBP'])):.1f} kJ/mol")
KHK = np.exp(16.7/RT37)*c['ATP']/c['ADP']; KG6 = np.exp(13.8/RT37)/m(c['Pi'])
print(f"  apparent K'_HK = {KHK:.2g}, K'_G6Pase = {KG6:.2g}, product = {KHK*KG6:.2g}")
# Where each enzyme would stop (SI Table S12, Figure S3)
r = c['G6P']/c['Glc']                                              # actual [G6P]/[Glc]
KATP = np.exp(30.5/RT37)                                           # M
print('Table: equilibrium points of the hexokinase/glucose-6-phosphatase loop, 37 C')
print(f"  K_ATP = {KATP:.2g} M; cell [ATP]/([ADP][Pi]) = {m(c['ATP'])/(m(c['ADP'])*m(c['Pi'])):.2g} /M; "
      f"equilibrium value 1/K_ATP = {1/KATP:.2g} /M")
print(f'  HK stops at [G6P]/[Glc] = {KHK:.2g}; G6Pase stops at [G6P]/[Glc] = {1/KG6:.2g}; ratio of the two = {KHK*KG6:.2g}')
print(f'  actual [G6P]/[Glc] = {r:.3f} ([Glc]/[G6P] = {1/r:.1f})')
print(f"  dG_HK = RT ln(Q/K') = {RT37*np.log(r/KHK):.1f}, dG_G6Pase = {RT37*np.log((1/r)/KG6):.1f}, "
      f"sum = {RT37*np.log(r/KHK) + RT37*np.log((1/r)/KG6):.1f} kJ/mol (dG_ATP = {dGATP:.1f})")
# Box 1: one turn of the hexokinase/glucose-6-phosphatase cycle
print('Box 1: one turn of the HK/G6Pase cycle, 37 C (25 C standard values)')
print(f'  standard K at 25 C: HK {np.exp(16.7/RT25):.0f}, G6Pase {np.exp(13.8/RT25):.0f}, '
      f'ATP hydrolysis {np.exp(30.5/RT25):.3g} (product {np.exp(16.7/RT25)*np.exp(13.8/RT25):.3g})')
QHK = m(c['G6P'])*m(c['ADP'])/(m(c['Glc'])*m(c['ATP'])); QG6 = m(c['Glc'])*m(c['Pi'])/m(c['G6P'])
QATP = m(c['ADP'])*m(c['Pi'])/m(c['ATP'])
print(f'  HK:     Q = {QHK:.3g}, RT ln Q = {RT37*np.log(QHK):.1f}, dG = {dG(-16.7, QHK):.1f} kJ/mol (reverse {-dG(-16.7, QHK):.1f})')
print(f'  G6Pase: Q = {QG6:.3g}, RT ln Q = {RT37*np.log(QG6):.1f}, dG = {dG(-13.8, QG6):.1f} kJ/mol')
print(f'  turn:   Q = {QATP:.3g}, RT ln Q = {RT37*np.log(QATP):.1f}, dG = {dG(-30.5, QATP):.1f} kJ/mol; '
      f'stops when Q = exp(30.5/RT) = {np.exp(30.5/RT37):.2g} M; Gamma = {np.exp(-dG(-30.5, QATP)/RT37):.2g}')
