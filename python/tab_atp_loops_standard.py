"""tab_atp_loops_standard.py -- SI Section S5.1, Table S6: standard free energies (25 degC) of the two
phosphorylation-dephosphorylation loops of upper glucose metabolism, K' = exp(-dG0'/RT).
MATLAB twin: matlab/tab_atp_loops_standard.m"""
import numpy as np
from common import RT25

names = ['hexokinase', 'glucose-6-phosphatase', 'phosphofructokinase-1', 'fructose-1,6-bisphosphatase', 'ATP hydrolysis']
dG0 = np.array([-16.7, -13.8, -14.2, -16.3, -30.5])
K = np.exp(-dG0/RT25)
print("Table: K' = exp(-dG0'/RT), 25 C")
for n, g, k in zip(names, dG0, K):
    print(f"  {n:<28s} dG0' = {g:6.1f} kJ/mol   K' = {k:.3g}")
print(f'  loop checks: K_HK K_G6Pase = {K[0]*K[1]:.3g}, K_PFK K_FBPase = {K[2]*K[3]:.3g}, K_ATP = {K[4]:.3g}')
