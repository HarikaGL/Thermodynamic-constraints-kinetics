"""haldane_aco2_data.py -- Main text Section 5.2, Table 6 and Figure 9c: Haldane test of the human aconitase (ACO2)
kinetics of Mansilla et al. (Free Radic. Biol. Med. 2023, 197, 71-84) against the aconitase equilibrium of Krebs
(Biochem. J. 1953, 54, 78-82).
Raw data: Figure 1 of Mansilla et al., file figure1.csv of github.com/smansilla16/Mansilla-S_2022, copied unchanged to
data/mansilla2023_figure1.csv. Conditions: 20 nM ACO2, 20 mM HEPES pH 7.8, 150 mM NaCl, 25 degC; cis-aconitate followed
at 240 nm (epsilon = 3.6 mM^-1 cm^-1). The three assays measure citrate -> free A (k_CA), isocitrate -> free A (k_IA)
and consumption of free A (k_AC + k_AI). Detailed balance for each pair gives k_AC = k_CA/K_CA and k_AI = k_IA*K_AI, so
k_AC + k_AI is fixed by the other two.
1. refits the Michaelis-Menten equation to the raw data of each substrate (least squares; standard errors from the
   covariance of the fit);
2. compares the measured specificity constant of cis-aconitate with the value detailed balance requires;
3. compares, without any fit, the measured rates at 3 uM cis-aconitate with the largest rate detailed balance allows;
4. checks that substrate depletion within the 60 s assay cannot explain the discrepancy.
MATLAB twin: matlab/haldane_aco2_data.m"""
import numpy as np
from scipy.optimize import curve_fit
from common import read_mansilla

SUB, S_ALL, V_ALL = read_mansilla()
ET = 0.020e-3                                                        # mM
f = np.array([0.909, 0.029, 0.062]); KCA, KAI = f[1]/f[0], f[2]/f[1]   # Krebs 1953: C : A : I at equilibrium


def data(sub, S0=None):
    """Substrate concentrations (uM) and rates (uM/s) of one assay; decimal commas in the file."""
    m = np.array([(s == sub) and (S0 is None or S == S0) for s, S in zip(SUB, S_ALL)])
    return S_ALL[m], V_ALL[m]


fit = {}
for sub in ['Citrate', 'Isocitrate', 'cis-Aconitate']:
    S, v = data(sub)
    p, c = curve_fit(lambda s, V, K: V*s/(K + s), S, v, p0=[v.max(), np.median(S)])
    e = np.sqrt(np.diag(c))
    kcat, Km = p[0]/(ET*1e3), p[1]
    eff = kcat/Km*1e3; seff = eff*np.hypot(e[0]/p[0], e[1]/p[1])
    fit[sub] = (eff, seff)
    lo = np.unique(S[S > 0])[0]; r = v[S == lo]/(ET*1e3)/lo*1e3
    print(f'{sub:13s} kcat {kcat:5.1f} s^-1  Km {Km:6.1f} uM  kcat/Km {eff:7.1f} +- {seff:5.1f} mM^-1 s^-1;'
          f'  v/(ET S) at {lo:g} uM = {r.min():.0f}-{r.max():.0f}')
eC, eI, eA = fit['Citrate'][0], fit['Isocitrate'][0], fit['cis-Aconitate'][0]
req = eC/KCA + eI*KAI
sreq = np.hypot(fit['Citrate'][1]/KCA, fit['Isocitrate'][1]*KAI)
print(f'\nHaldane (detailed balance per pair): k_AC = {eC/KCA:.1f}, k_AI = {eI*KAI:.1f}; '
      f'required k_AC + k_AI = {req:.0f} +- {sreq:.0f}')
print(f'measured (fit) {eA:.0f} +- {fit["cis-Aconitate"][1]:.0f} -> ratio {eA/req:.2f}')
# published constants (Mansilla et al., Table 1, mean +- SEM), as used in Table 6 of the article
pub = dict(C=(10.7, 0.6), I=(140.0, 10.0), A=(3000.0, 200.0))
reqp = pub['C'][0]/KCA + pub['I'][0]*KAI
sreqp = np.hypot(pub['C'][1]/KCA, pub['I'][1]*KAI)
print(f'published constants: required k_AC + k_AI = {reqp:.0f} +- {sreqp:.0f}; measured {pub["A"][0]:.0f} +- '
      f'{pub["A"][1]:.0f} -> ratio {pub["A"][0]/reqp:.1f}')
S, v = data('cis-Aconitate', 3.0)
vmax = req*ET*3e-3*1e3                                               # uM/s at 3 uM
print(f'model-free: at 3 uM cis-aconitate the measured rates {v.min():.3f}-{v.max():.3f} uM/s exceed the largest rate '
      f'Haldane allows, {vmax:.3f} uM/s, by {v.min()/vmax:.1f}-{v.max()/vmax:.1f}x')
print('\nsubstrate depletion within the 60 s assay window (largest change of free A, set by the fast partial equilibria):')
for sub, S0, dmax in [('Citrate', 200.0, 200*KCA/(1 + KCA)), ('Isocitrate', 20.0, 20/(1 + KAI)),
                      ('cis-Aconitate', 3.0, 3*(1 - f[1]))]:
    _, vv = data(sub, S0)
    print(f'  {sub:13s} {S0:4g} uM: free A can change by at most {dmax:.2f} uM (dA240 = {dmax*3.6e-3:.4f}); '
          f'at the measured rate this takes {dmax/vv.max():.0f}-{dmax/vv.min():.0f} s')
