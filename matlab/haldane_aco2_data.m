function haldane_aco2_data
%HALDANE_ACO2_DATA  Main text Section 5.2, Table 6 and Figure 9c: Haldane test of the human aconitase (ACO2)
%   kinetics of Mansilla et al. (Free Radic. Biol. Med. 2023, 197, 71-84) against the aconitase equilibrium of
%   Krebs (Biochem. J. 1953, 54, 78-82).  Raw data: data/mansilla2023_figure1.csv (Figure 1 of Mansilla et al.,
%   from github.com/smansilla16/Mansilla-S_2022).  20 nM ACO2, 20 mM HEPES pH 7.8, 150 mM NaCl, 25 degC;
%   cis-aconitate followed at 240 nm.  The assays measure k_CA, k_IA and k_AC + k_AI; detailed balance for each
%   pair gives k_AC = k_CA/K_CA and k_AI = k_IA*K_AI.
%   1. refits the Michaelis-Menten equation to each substrate (least squares by fminsearch; standard errors
%      from the covariance s^2 (J'J)^-1, as in scipy's curve_fit);
%   2. compares the measured specificity constant of cis-aconitate with the value detailed balance requires;
%   3. compares, without any fit, the measured rates at 3 uM cis-aconitate with the largest rate allowed;
%   4. checks that substrate depletion within the 60 s assay cannot explain the discrepancy.
%   Python twin: python/haldane_aco2_data.py
P = project_setup();
[sub, S_all, v_all] = read_mansilla(fullfile(P.data, 'mansilla2023_figure1.csv'));
ET = 0.020e-3;                                                      % mM
f = [0.909 0.029 0.062]; KCA = f(2)/f(1); KAI = f(3)/f(2);          % Krebs 1953: C : A : I at equilibrium
names = {'Citrate', 'Isocitrate', 'cis-Aconitate'}; eff = zeros(1, 3); seff = eff;
opt = optimset('TolX', 1e-12, 'TolFun', 1e-16, 'MaxFunEvals', 1e5, 'MaxIter', 1e5);
for i = 1:3
    m = strcmp(sub, names{i}); S = S_all(m); v = v_all(m);
    p = fminsearch(@(p) sum((v - p(1)*S./(p(2) + S)).^2), [max(v) median(S)], opt);
    Jm = [S./(p(2) + S), -p(1)*S./(p(2) + S).^2];                    % Jacobian of the model
    s2 = sum((v - p(1)*S./(p(2) + S)).^2)/(numel(S) - 2);
    e = sqrt(diag(s2*inv(Jm'*Jm)))';                                 %#ok<MINV>
    kcat = p(1)/(ET*1e3); Km = p(2);
    eff(i) = kcat/Km*1e3; seff(i) = eff(i)*hypot(e(1)/p(1), e(2)/p(2));
    lo = min(S(S > 0)); r = v(S == lo)/(ET*1e3)/lo*1e3;
    fprintf('%-13s kcat %5.1f s^-1  Km %6.1f uM  kcat/Km %7.1f +- %5.1f mM^-1 s^-1;  v/(ET S) at %g uM = %.0f-%.0f\n', ...
            names{i}, kcat, Km, eff(i), seff(i), lo, min(r), max(r));
end
req = eff(1)/KCA + eff(2)*KAI; sreq = hypot(seff(1)/KCA, seff(2)*KAI);
fprintf('\nHaldane (detailed balance per pair): k_AC = %.1f, k_AI = %.1f; required k_AC + k_AI = %.0f +- %.0f\n', ...
        eff(1)/KCA, eff(2)*KAI, req, sreq);
fprintf('measured (fit) %.0f +- %.0f -> ratio %.2f\n', eff(3), seff(3), eff(3)/req);
% published constants (Mansilla et al., Table 1, mean +- SEM), as used in Table 6 of the article
pC = [10.7 0.6]; pI = [140 10]; pA = [3000 200];
reqp = pC(1)/KCA + pI(1)*KAI; sreqp = hypot(pC(2)/KCA, pI(2)*KAI);
fprintf('published constants: required k_AC + k_AI = %.0f +- %.0f; measured %.0f +- %.0f -> ratio %.1f\n', ...
        reqp, sreqp, pA(1), pA(2), pA(1)/reqp);
m = strcmp(sub, 'cis-Aconitate') & S_all == 3; v = v_all(m); vmax = req*ET*3e-3*1e3;
fprintf('model-free: at 3 uM cis-aconitate the measured rates %.3f-%.3f uM/s exceed the largest rate Haldane allows, %.3f uM/s, by %.1f-%.1fx\n', ...
        min(v), max(v), vmax, min(v)/vmax, max(v)/vmax);
fprintf('\nsubstrate depletion within the 60 s assay window (largest change of free A, set by the fast partial equilibria):\n');
S0 = [200 20 3]; dmax = [200*KCA/(1 + KCA), 20/(1 + KAI), 3*(1 - f(2))];
for i = 1:3
    vv = v_all(strcmp(sub, names{i}) & S_all == S0(i));
    fprintf('  %-13s %4g uM: free A can change by at most %.2f uM (dA240 = %.4f); at the measured rate this takes %.0f-%.0f s\n', ...
            names{i}, S0(i), dmax(i), dmax(i)*3.6e-3, dmax(i)/max(vv), dmax(i)/min(vv));
end
end
