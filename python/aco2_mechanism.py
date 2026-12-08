"""aco2_mechanism.py -- Main text Section 5.2 (Figures 7-9) and SI Section S7.4 (Tables S16-S18): human aconitase
(ACO2) as an enzyme mechanism inside the open citric acid cycle; detailed balance, Wegscheider and Haldane.

States E, EC (E.citrate), EAc (E.cis-aconitate, citrate orientation), EAi (E.cis-aconitate, isocitrate orientation,
after the 180 degree flip), EI (E.isocitrate). Units mM and s.
  step 1  E + C   <=> EC           step 5  EI  <=> E + I
  step 2  EC      <=> EAc + H2O    step 6  EAc <=> E + A   (release, citrate orientation)
  step 3  EAc     <=> EAi (flip)   step 7  EAi <=> E + A   (release, isocitrate orientation)
  step 4  EAi + H2O <=> EI
Equilibrium (Krebs 1953, pH 7.4, 25 degC): C : A : I = 0.909 : 0.029 : 0.062.
Kinetic targets: Mansilla et al. 2023, Table 1 (20 mM HEPES pH 7.8, 150 mM NaCl, 25 degC, 20 nM enzyme, no Mg2+).
All three assays follow cis-aconitate at 240 nm: from citrate = formation of free A (k_CA), from isocitrate =
formation of free A (k_IA), from cis-aconitate = consumption of free A (k_AC + k_AI).

Running this file prints every number of the article that comes from the model (sections 1-6 below).
`python aco2_mechanism.py fit` repeats the fit that produced the consistent set P_FIT (eleven free constants, multistart
least squares on a log scale with a weak prior; about a minute). The MATLAB twin, matlab/aco2_mechanism.m, uses the
same P_FIT and prints the same report; the fit itself is provided in Python only.
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp

f = np.array([0.909, 0.029, 0.062])
KCA, KAI = f[1]/f[0], f[2]/f[1]                     # Haldane targets for the routes C->A and A->I
FREE = ['k1', 'km1', 'k2', 'k3', 'k4', 'km4', 'k5', 'k6', 'km6', 'k7', 'km7']
# One consistent parameter set: the fit with the cis-aconitate specificity constant set to the value Haldane requires
P_FIT = dict(k1=273., km1=304., k2=77.6, k3=76.4, k4=71.1, km4=82.5, k5=31.0, k6=135., km6=328., k7=32.2, km7=866.)
ET_MODEL = 0.010                                    # 10 uM aconitase (illustrative)
JCS, KEXP = 0.005, 0.002                            # citrate supply (mM/s) and export (s^-1) in the open circuit


def full(p):
    """Free constants -> all 14, with Haldane (C->A, A->I) and Wegscheider (empty route -6, 3, 7) imposed exactly."""
    k = dict(zip(FREE, p))
    K1, K6, K7, K4 = k['k1']/k['km1'], k['k6']/k['km6'], k['k7']/k['km7'], k['k4']/k['km4']
    k['km2'] = k['k2']/(KCA/(K1*K6))                # Haldane C->A: K1 K2 K6 = K_CA
    k['km3'] = k['k3']/(K6/K7)                      # Wegscheider: K3 K7 / K6 = 1
    k['km5'] = k['k5']/(KAI*K7/K4)                  # Haldane A->I: K4 K5 / K7 = K_AI
    return k


def kset(p=None, mult=None):
    """The consistent set (or another free set p); mult scales km6/km7 AFTER the dependent constants are fixed."""
    p = P_FIT if p is None else p
    k = full([p[n] for n in FREE])
    for name, factor in (mult or {}).items():
        k[name] *= factor
    return k


def Kvec(k):
    return np.array([k[f'k{i}']/k[f'km{i}'] for i in range(1, 8)])


def rates(k, e, C, A, I):
    """Net rates v1..v7 (mM/s) for enzyme forms e = [E, EC, EAc, EAi, EI]."""
    E, EC, EAc, EAi, EI = e
    return np.array([k['k1']*E*C - k['km1']*EC, k['k2']*EC - k['km2']*EAc, k['k3']*EAc - k['km3']*EAi,
                     k['k4']*EAi - k['km4']*EI, k['k5']*EI - k['km5']*E*I, k['k6']*EAc - k['km6']*E*A,
                     k['k7']*EAi - k['km7']*E*A])


def oneway(k, y):
    """Forward and reverse one-way rates of the seven steps at state y = [C, A, I, E, EC, EAc, EAi, EI]."""
    C, A, I, E, EC, EAc, EAi, EI = y
    vf = np.array([k['k1']*E*C, k['k2']*EC, k['k3']*EAc, k['k4']*EAi, k['k5']*EI, k['k6']*EAc, k['k7']*EAi])
    vr = np.array([k['km1']*EC, k['km2']*EAc, k['km3']*EAi, k['km4']*EI, k['km5']*E*I, k['km6']*E*A, k['km7']*E*A])
    return vf, vr


def enzyme_ss(k, C, A, I, ET=1.0):
    """Enzyme steady state at fixed metabolite concentrations (linear in the enzyme forms)."""
    a1, b1 = k['k1']*C, k['km1']; a2, b2 = k['k2'], k['km2']; a3, b3 = k['k3'], k['km3']
    a4, b4 = k['k4'], k['km4']; a5, b5 = k['k5'], k['km5']*I
    a6, b6 = k['k6'], k['km6']*A; a7, b7 = k['k7'], k['km7']*A
    M = np.array([[-(a1+b5+b6+b7), b1, a6, a7, a5],
                  [a1, -(b1+a2), b2, 0, 0],
                  [b6, a2, -(b2+a3+a6), b3, 0],
                  [b7, 0, a3, -(b3+a4+a7), b4],
                  [1.0, 1.0, 1.0, 1.0, 1.0]])
    return np.linalg.solve(M, [0, 0, 0, 0, ET])


def initial(k, which):
    """kcat and kcat/Km as assayed at 240 nm (ET = 1): formation of free A from C or I; consumption of free A from A."""
    def v(S):
        C, A, I = [S if w == which else 0.0 for w in 'CAI']
        r = rates(k, enzyme_ss(k, C, A, I), C, A, I)
        return {'C': r[5] + r[6], 'A': -(r[5] + r[6]), 'I': r[5] + r[6]}[which]
    return v(1e5), v(1e-7)/1e-7


def haldane_test(eC=10.7, eA=3000., eI=140.):
    """Model-independent Haldane test of the measured specificity constants (main text eq 34)."""
    kAC, kAI = eC/KCA, eI*KAI
    return dict(k_AC=kAC, k_AI=kAI, eA_required=kAC + kAI, ratio=eA/(kAC + kAI))


def rhs(t, y, k, jcs=0.0, kidh=0.0, kexp=0.0):
    C, A, I = y[:3]
    v = rates(k, y[3:], C, A, I)
    return [jcs - kexp*C - v[0], v[5] + v[6], v[4] - kidh*I,
            -v[0] + v[4] + v[5] + v[6], v[0] - v[1], v[1] - v[2] - v[5], v[2] - v[3] - v[6], v[3] - v[4]]


def simulate(k, y0, T, jcs=0.0, kidh=0.0, kexp=0.0, t_eval=None):
    return solve_ivp(lambda t, y: rhs(t, y, k, jcs, kidh, kexp), [0, T], y0, method='LSODA',
                     rtol=1e-10, atol=1e-14, t_eval=t_eval)


def y0_sealed():
    return [0.5, 0, 0, ET_MODEL, 0, 0, 0, 0]


def clean(x, tol=5e-7):
    """Set round-off values to zero so that they do not print as -0.000."""
    x = np.array(x, dtype=float)
    x[np.abs(x) < tol] = 0.0
    return x


def fmt(x, spec):
    return ' '.join(format(v, spec) for v in x)


def report():
    RT = 2.479                                       # kJ/mol, 25 degC
    h = haldane_test()
    print('=== 1. Haldane test of the measured specificity constants (Mansilla 2023) against Krebs 1953 ===')
    print(f"   k_AC = {h['k_AC']:.2f}, k_AI = {h['k_AI']:.2f}, required k_AC + k_AI = {h['eA_required']:.2f}, "
          f"measured 3000 -> ratio {h['ratio']:.2f}")
    k = kset(); K = Kvec(k)
    print('\n=== 2. Consistent set (cis-aconitate kcat/Km set to the required value) ===')
    for i in range(1, 8):
        print(f"   step {i}: kf = {k[f'k{i}']:.4g}, kb = {k[f'km{i}']:.4g}, K = {K[i-1]:.4g}")
    for w in 'CAI':
        kc, eff = initial(k, w)
        print(f'   {w}: kcat {kc:.2f} s^-1, kcat/Km {eff:.1f} mM^-1 s^-1, Km {kc/eff*1e3:.1f} uM')
    print(f'   Wegscheider, empty route (-6, 3, 7): K3 K7 / K6 = {K[2]*K[6]/K[5]:.6f}')
    print(f'   Haldane C->A (1,2,6) = {K[0]*K[1]*K[5]:.5f}; A->I (-7,4,5) = {K[3]*K[4]/K[6]:.4f}; '
          f'C->I (1,2,3,4,5) = {np.prod(K[:5]):.5f}; metabolites K_CA K_AI K_IC = {KCA*KAI*(f[0]/f[2]):.6f}')
    # sealed flask
    y0 = y0_sealed()
    y = simulate(k, y0, 200).y[:, -1]
    vf, vr = oneway(k, y)
    print('\n=== 3. Sealed flask, 500 uM citrate, 10 uM enzyme ===')
    print(f'   free C A I (uM): {fmt(y[:3]*1e3, ".2f")}; fractions {fmt(y[:3]/y[:3].sum(), ".4f")}')
    print(f'   enzyme forms E EC EAc EAi EI (uM): {fmt(y[3:]*1e3, ".3f")}')
    print(f'   one-way forward (uM/s): {fmt(vf*1e3, ".2f")}')
    print(f'   one-way reverse (uM/s): {fmt(vr*1e3, ".2f")}')
    print(f'   conservation: E_T = {y[3:].sum()*1e3:.4f} uM; S_T = {(y[:3].sum() + y[4:].sum())*1e3:.4f} uM')
    print(f'   detailed balance check, step 1: [E.C]/([E][C]) = {y[4]/(y[3]*y[0]):.4f} mM^-1 = K1 = {K[0]:.4f}')
    N = np.array([[-1, 0, 0, 0, 0, 0, 0], [0, 0, 0, 0, 0, 1, 1], [0, 0, 0, 0, 1, 0, 0], [-1, 0, 0, 0, 1, 1, 1],
                  [1, -1, 0, 0, 0, 0, 0], [0, 1, -1, 0, 0, -1, 0], [0, 0, 1, -1, 0, 0, -1], [0, 0, 0, 1, -1, 0, 0]])
    r, re_ = np.linalg.matrix_rank(N), np.linalg.matrix_rank(N[3:])
    print(f'   all 8 species: rank {r} -> loops {7 - r} (empty route), conservation relations {8 - r} (E_T, S_T)')
    print(f'   enzyme forms only: rank {re_} -> loops {7 - re_}, conservation relations {5 - re_} (E_T)')
    # open circuit
    flux0 = None
    for lab, kI in [('IDH active', 0.2), ('IDH inhibited 90%', 0.02)]:
        y = simulate(k, y0, 3e4, JCS, kI, KEXP).y[:, -1]; C, A, I = y[:3]
        v = rates(k, y[3:], C, A, I); vf, vr = oneway(k, y)
        loop = (vr[5]*vf[2]*vf[6])/(vf[5]*vr[2]*vr[6])
        print(f'\n=== 4. Open circuit, {lab} (k_IDH = {kI:g} s^-1) ===')
        print(f'   C A I (uM): {fmt(y[:3]*1e3, ".2f")}; [I]/[C] = {I/C:.4f}, [A]/[C] = {A/C:.4f}, '
              f'dG(C->I) = {RT*np.log((I/C)/(KCA*KAI)):.3f} kJ/mol')
        print(f'   net step fluxes (uM/s): {fmt(clean(v*1e3, 5e-4), ".3f")}')
        print(f'   flip (step 3) {v[2]*1e3:.3f}; free cis-aconitate released (6) {v[5]*1e3:.3f} and rebound (-7) {-v[6]*1e3:.3f}')
        print(f'   IDH {kI*I*1e3:.3f}, export {KEXP*C*1e3:.3f}; one-way ratio around the empty route = {loop:.6f}')
        if flux0 is None:
            flux0 = kI*I
    # wrong constants
    for lab, mult in [('Kd(A) 5x tighter in BOTH orientations (km6, km7 x5)', dict(km6=5, km7=5)),
                      ('Kd(A) 5x tighter in the citrate orientation only (km6 x5)', dict(km6=5))]:
        kk = kset(mult=mult); K = Kvec(kk)
        y = simulate(kk, y0, 400).y[:, -1]; v = rates(kk, y[3:], *y[:3])
        yo = simulate(kk, y0, 3e4, JCS, 0.2, KEXP).y[:, -1]
        kc, eff = initial(kk, 'A')
        print(f'\n=== 5. Wrong constant: {lab} ===')
        print(f'   Wegscheider (empty route) = {K[2]*K[6]/K[5]:.3f}; Haldane C->A = {K[0]*K[1]*K[5]:.5f} '
              f'(target {KCA:.5f}), A->I = {K[3]*K[4]/K[6]:.3f} (target {KAI:.3f}); '
              f'C->A via flip (1,2,3,7) = {K[0]*K[1]*K[2]*K[6]:.5f}')
        print(f'   cis-aconitate kcat/Km now {eff:.1f} mM^-1 s^-1')
        print(f'   sealed: free fractions {fmt(y[:3]/y[:3].sum(), ".4f")}; net step fluxes (uM/s) {fmt(clean(v*1e3, 5e-4), ".3f")}')
        print(f'   open circuit (IDH active): C->I flux {0.2*yo[2]*1e3:.3f} uM/s, change {int(round(100*(0.2*yo[2]/flux0 - 1))):+d}%')


def fit(n_starts=30):
    """Refit the eleven free constants (log scale) to the six targets with kcat/Km(cis-aconitate) = 634.7."""
    from scipy.optimize import least_squares
    tgt = dict(kcatC=10.2, effC=10.7, kcatA=23.8, effA=634.7, kcatI=14.1, effI=140.)
    prior = np.array([3, 2, 2, 2, 2, 2, 2, 2, 3, 2, 3])*np.log(10)

    def resid(lp):
        k = full(np.exp(lp)); out = []
        for w in 'CAI':
            kc, eff = initial(k, w)
            out += [np.log(kc/tgt['kcat'+w]), np.log(eff/tgt['eff'+w])]
        return np.r_[out, 0.05*(lp - prior)]       # weak prior: binding ~1e3 mM^-1 s^-1, unimolecular ~1e2 s^-1
    best = None
    for seed in range(n_starts):
        lp0 = prior + np.random.default_rng(seed).normal(0, 1.5, 11)
        r = least_squares(resid, lp0, bounds=(np.log(1e-2), np.log(1e7)))
        if best is None or r.cost < best.cost:
            best = r
    p = dict(zip(FREE, np.exp(best.x)))
    print('fitted free constants (compare P_FIT):')
    print('   ' + ', '.join(f'{n} = {p[n]:.4g}' for n in FREE))
    return p


if __name__ == '__main__':
    if 'fit' in sys.argv[1:]:
        fit()
    else:
        report()
