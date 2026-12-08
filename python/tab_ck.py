"""tab_ck.py -- SI Section S7.3, Tables S13-S15 (and main text Section 5.2, creatine kinase paragraph):
the five-step test on the creatine kinase constants of Morrison & James (1965).
Empty routes (boxes) L1-L4, catalytic routes R1-R4 against the measured K_eq, the spread of L3 and L4 over repeated
determinations, and the single-constant repairs of L3.  Model in ck_model.py.  MATLAB twin: matlab/tab_ck.m"""
import itertools
import numpy as np
from ck_model import STATES, STEPS, KD, SE, V1, V2, sV1, sV2, H, KEQ_MEAS, LOOPS, ROUTES, prod
from common import bracket

print('Creatine kinase (Morrison & James 1965), pH 8.0, 30 C')
print(f'  states {len(STATES)}, steps {len(STEPS)}, independent loops {len(STEPS) - len(STATES) + 1}; '
      f'K5 = V1/V2 = {V1/V2:.3f}')
print('Table S14, empty routes (product must be 1):')
for name, path in LOOPS:
    print(f'  {name} {bracket(path)}: product = {prod(path):.3f}')
l3 = [prod(dict(LOOPS)['L3'], dict(KD, Kia=a, Kip=p, KIp=ip)) for a in (0.17, 0.14) for p in (15.6, 19.0) for ip in (8.0, 16.5)]
print(f'  L3 over repeated determinations (Kia 0.14-0.17, Kip 15.6-19, KIp 8-16.5): {min(l3):.2f}-{max(l3):.2f}')
l4 = [prod(dict(LOOPS)['L4'], dict(KD, Kiq=q, Kib=b, KIb=Ib, KIq=Iq))
      for q, b, Ib, Iq in itertools.product((1.2, 0.71, 1.34), (8.6, 6.7, 4.1), (20.6, 14.0), (2.79, 3.5))]
print(f'  L4 over repeated determinations (Kiq 0.71-1.34, Kib 4.1-8.6, KIb 14-20.6, KIq 2.79-3.5): '
      f'{min(l4):.2f}-{max(l4):.2f}')
t5 = dict(KD, Kiq=1.34); t8 = dict(KD, Kib=4.1, KIb=14.0, KIq=3.5)
print(f'  L4 with one experiment each: Morrison-James Table 5 set {prod(dict(LOOPS)["L4"], t5):.2f}, '
      f'Morrison-James Table 8 set {prod(dict(LOOPS)["L4"], t8):.2f}')
print(f'Table S14, catalytic routes (product x [H+] must be K_eq = {KEQ_MEAS:.1e} M):')
for name, path in ROUTES:
    print(f'  {name} {bracket(path)}: K_eq = {prod(path)*H:.3g} M, ratio to measured = {prod(path)*H/KEQ_MEAS:.2f}')
rel = np.sqrt((sV1/V1)**2 + (sV2/V2)**2 + sum((SE[s]/KD[s])**2 for s in ['Kia', 'Kb', 'Kip', 'Kq']))
print(f'  R1 uncertainty: +/- {prod(dict(ROUTES)["R1"])*H*rel:.2g} M')
L3 = prod(dict(LOOPS)['L3']); f = 1/L3
print(f'Table S15, single-constant repairs of L3 = {L3:.3f} (factor {f:.3f}):')
for sym, mult in [('KIa', 1/f), ('KIp', f), ('Kip', 1/f), ('Kia', f)]:
    kd = dict(KD); kd[sym] = KD[sym]*mult
    d = (kd[sym] - KD[sym])/SE[sym]
    r = ', '.join(f'{prod(p, kd)*H/KEQ_MEAS:.2f}' for _, p in ROUTES)
    print(f'  {sym}: {KD[sym]:g} -> {kd[sym]:.3g} ({d:+.1f} SE); L1 = {prod(dict(LOOPS)["L1"], kd):.2f}, '
          f'L2 = {prod(dict(LOOPS)["L2"], kd):.2f}, L3 = {prod(dict(LOOPS)["L3"], kd):.2f}; routes/K_eq = {r}')
