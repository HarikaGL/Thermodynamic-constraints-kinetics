function aco2_mechanism
%ACO2_MECHANISM  Main text Section 5.2 (Figures 7-9) and SI Section S7.4 (Tables S16-S18): human aconitase (ACO2)
%   as an enzyme mechanism inside the open citric acid cycle; detailed balance, Wegscheider and Haldane.
%   States E, EC, EAc, EAi, EI (units mM and s).  Steps: 1 E+C<=>EC, 2 EC<=>EAc+H2O, 3 EAc<=>EAi (flip),
%   4 EAi+H2O<=>EI, 5 EI<=>E+I, 6 EAc<=>E+A, 7 EAi<=>E+A.  Equilibrium: Krebs 1953 (0.909 : 0.029 : 0.062,
%   pH 7.4, 25 degC).  Kinetic targets: Mansilla et al. 2023, Table 1.  The consistent set P_FIT was obtained
%   with python/aco2_mechanism.py fit; this file uses the same values and prints the same report.
%   The model functions are in aco2_model.m (shared with fig_aco2.m).  Python twin: python/aco2_mechanism.py
M = aco2_model(); RT = 2.479;                       % kJ/mol, 25 degC
h = M.haldane_test(10.7, 3000, 140);
fprintf('=== 1. Haldane test of the measured specificity constants (Mansilla 2023) against Krebs 1953 ===\n');
fprintf('   k_AC = %.2f, k_AI = %.2f, required k_AC + k_AI = %.2f, measured 3000 -> ratio %.2f\n', h.k_AC, h.k_AI, h.req, h.ratio);
k = M.kset(struct()); K = k.f./k.b;
fprintf('\n=== 2. Consistent set (cis-aconitate kcat/Km set to the required value) ===\n');
for i = 1:7, fprintf('   step %d: kf = %.4g, kb = %.4g, K = %.4g\n', i, k.f(i), k.b(i), K(i)); end
w = 'CAI';
for i = 1:3
    [kc, ef] = M.initial(k, i);
    fprintf('   %s: kcat %.2f s^-1, kcat/Km %.1f mM^-1 s^-1, Km %.1f uM\n', w(i), kc, ef, kc/ef*1e3);
end
fprintf('   Wegscheider, empty route (-6, 3, 7): K3 K7 / K6 = %.6f\n', K(3)*K(7)/K(6));
fprintf('   Haldane C->A (1,2,6) = %.5f; A->I (-7,4,5) = %.4f; C->I (1,2,3,4,5) = %.5f; metabolites K_CA K_AI K_IC = %.6f\n', ...
        K(1)*K(2)*K(6), K(4)*K(5)/K(7), prod(K(1:5)), M.KCA*M.KAI*(M.f(1)/M.f(3)));
y0 = M.y0_sealed();
y = M.simulate(k, y0, 200, 0, 0, 0); [vf, vr] = M.oneway(k, y);
fprintf('\n=== 3. Sealed flask, 500 uM citrate, 10 uM enzyme ===\n');
fprintf('   free C A I (uM): %s; fractions %s\n', fmt(y(1:3)*1e3, '%.2f'), fmt(y(1:3)/sum(y(1:3)), '%.4f'));
fprintf('   enzyme forms E EC EAc EAi EI (uM): %s\n', fmt(y(4:8)*1e3, '%.3f'));
fprintf('   one-way forward (uM/s): %s\n', fmt(vf*1e3, '%.2f'));
fprintf('   one-way reverse (uM/s): %s\n', fmt(vr*1e3, '%.2f'));
fprintf('   conservation: E_T = %.4f uM; S_T = %.4f uM\n', sum(y(4:8))*1e3, (sum(y(1:3)) + sum(y(5:8)))*1e3);
fprintf('   detailed balance check, step 1: [E.C]/([E][C]) = %.4f mM^-1 = K1 = %.4f\n', y(5)/(y(4)*y(1)), K(1));
N = [-1 0 0 0 0 0 0; 0 0 0 0 0 1 1; 0 0 0 0 1 0 0; -1 0 0 0 1 1 1; 1 -1 0 0 0 0 0; 0 1 -1 0 0 -1 0; 0 0 1 -1 0 0 -1; 0 0 0 1 -1 0 0];
r = rank(N); re = rank(N(4:8, :));
fprintf('   all 8 species: rank %d -> loops %d (empty route), conservation relations %d (E_T, S_T)\n', r, 7 - r, 8 - r);
fprintf('   enzyme forms only: rank %d -> loops %d, conservation relations %d (E_T)\n', re, 7 - re, 5 - re);
labs = {'IDH active', 'IDH inhibited 90%%'}; kIs = [0.2 0.02]; flux0 = NaN;
for i = 1:2
    kI = kIs(i);
    y = M.simulate(k, y0, 3e4, M.JCS, kI, M.KEXP); C = y(1); A = y(2); I = y(3);
    v = M.rates(k, y); [vf, vr] = M.oneway(k, y);
    loop = (vr(6)*vf(3)*vf(7))/(vf(6)*vr(3)*vr(7));
    fprintf(['\n=== 4. Open circuit, ' labs{i} ' (k_IDH = %g s^-1) ===\n'], kI);
    fprintf('   C A I (uM): %s; [I]/[C] = %.4f, [A]/[C] = %.4f, dG(C->I) = %.3f kJ/mol\n', fmt(y(1:3)*1e3, '%.2f'), ...
            I/C, A/C, RT*log((I/C)/(M.KCA*M.KAI)));
    fprintf('   net step fluxes (uM/s): %s\n', fmt(clean(v*1e3, 5e-4), '%.3f'));
    fprintf('   flip (step 3) %.3f; free cis-aconitate released (6) %.3f and rebound (-7) %.3f\n', v(3)*1e3, v(6)*1e3, -v(7)*1e3);
    fprintf('   IDH %.3f, export %.3f; one-way ratio around the empty route = %.6f\n', kI*I*1e3, M.KEXP*C*1e3, loop);
    if isnan(flux0), flux0 = kI*I; end
end
labs = {'Kd(A) 5x tighter in BOTH orientations (km6, km7 x5)', 'Kd(A) 5x tighter in the citrate orientation only (km6 x5)'};
mults = {struct('km6', 5, 'km7', 5), struct('km6', 5)};
for i = 1:2
    kk = M.kset(mults{i}); K = kk.f./kk.b;
    y = M.simulate(kk, y0, 400, 0, 0, 0); v = M.rates(kk, y);
    yo = M.simulate(kk, y0, 3e4, M.JCS, 0.2, M.KEXP);
    [~, ef] = M.initial(kk, 2);
    fprintf('\n=== 5. Wrong constant: %s ===\n', labs{i});
    fprintf('   Wegscheider (empty route) = %.3f; Haldane C->A = %.5f (target %.5f), A->I = %.3f (target %.3f); C->A via flip (1,2,3,7) = %.5f\n', ...
            K(3)*K(7)/K(6), K(1)*K(2)*K(6), M.KCA, K(4)*K(5)/K(7), M.KAI, K(1)*K(2)*K(3)*K(7));
    fprintf('   cis-aconitate kcat/Km now %.1f mM^-1 s^-1\n', ef);
    fprintf('   sealed: free fractions %s; net step fluxes (uM/s) %s\n', fmt(y(1:3)/sum(y(1:3)), '%.4f'), fmt(clean(v*1e3, 5e-4), '%.3f'));
    fprintf('   open circuit (IDH active): C->I flux %.3f uM/s, change %+d%%\n', 0.2*yo(3)*1e3, round(100*(0.2*yo(3)/flux0 - 1)));
end
end

function s = fmt(x, spec)
s = strjoin(arrayfun(@(v) sprintf(spec, v), x(:)', 'UniformOutput', false), ' ');
end

function x = clean(x, tol)
x(abs(x) < tol) = 0;
end
