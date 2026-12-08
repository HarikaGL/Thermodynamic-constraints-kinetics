%TAB_PGI_HALDANE  Main text Section 3 (phosphoglucose isomerase example) and SI Table S11 / Section S7.1:
%   constants of the PGI example, one-way rates and Gamma = Keq[G6P]/[F6P], relaxation in a closed
%   vessel, the effect of one inconsistent Michaelis constant, and the "safe form" of the rate law.
%   Python twin: python/tab_pgi_haldane.py
P = project_setup(); RT25 = P.RT25;
fprintf('Keq from dG0 = +1.7 kJ/mol: %.3f (0.50 is used)\n', exp(-1.7/RT25));
Keq = 0.50; k1 = 100; km1 = 200; k2 = 100; ET = 1e-3;          % mM^-1 s^-1, s^-1, s^-1, mM
km2 = k1*k2/(km1*Keq);
KmS = (km1 + k2)/k1; KmP = (km1 + k2)/km2; Vf = k2*ET; Vr = km1*ET;
fprintf('Table: k-2 = %g mM^-1 s^-1, KmS = %.1f mM, KmP = %.1f mM, Vf = %.2f, Vr = %.2f mM/s, Haldane check %.2f\n', ...
        km2, KmS, KmP, Vf, Vr, Vf*KmP/(Vr*KmS));
vp = @(S, Pc, KmP_) (Vf*S/KmS)./(1 + S/KmS + Pc/KmP_);          % forward one-way rate
vm = @(S, Pc, KmP_) (Vr*Pc/KmP_)./(1 + S/KmS + Pc/KmP_);        % reverse one-way rate
for Pc = [0 0.5 1]
    fprintf('  [G6P] = 1, [F6P] = %.1f mM: v = %+.4f mM/s, v+ = %.4f, v- = %.4f, Gamma = %g\n', ...
            Pc, vp(1, Pc, KmP) - vm(1, Pc, KmP), vp(1, Pc, KmP), vm(1, Pc, KmP), Keq/Pc);
end
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-13);
for KmP_ = [KmP 1.0]
    Kimp = Vf*KmP_/(Vr*KmS);
    [~, y] = ode45(@(t, y) [-1; 1]*(vp(y(1), y(2), KmP_) - vm(y(1), y(2), KmP_)), [0 2000], [1; 0], opts);
    fprintf('  KmP = %.1f mM: implied Keq = %.4f, closed vessel ends at G6P = %.3f, F6P = %.3f mM (analytic F6P = %.3f)\n', ...
            KmP_, Kimp, y(end, 1), y(end, 2), Kimp/(1 + Kimp));
end
fprintf('  loop of the wrong and a correct enzyme: Gamma = %.3f\n', (Vf*1.0/(Vr*KmS))/Keq);
% "Why the safe form is safe": [G6P] = 1 mM, [F6P] = 0.3 mM, KmP wrongly entered as 1.0 mM
S = 1; Pc = 0.3; Q = Pc/S; dG = RT25*log(Q/Keq);
fprintf('Safe form: Q = %.2f, Q/Keq = %.2f, dG = %.2f kJ/mol, driving factor 1 - Q/Keq = %.2f\n', Q, Q/Keq, dG, 1 - Q/Keq);
D = @(KmP_) 1 + S/KmS + Pc/KmP_;
v_true = (Vf*S/KmS)*(1 - Q/Keq)/D(KmP);                          % correct constants
v_four = (Vf*S/KmS - Vr*Pc/1.0)/D(1.0);                          % four-parameter form, Vr kept, KmP = 1.0
v_safe = (Vf*S/KmS)*(1 - Q/Keq)/D(1.0);                          % safe form, KmP = 1.0
fprintf('  correct: v+ = %.4f, v = %+.4f mM/s\n', (Vf*S/KmS)/D(KmP), v_true);
fprintf('  four-parameter form, KmP = 1.0: implied Keq = %.3f, v = %+.4f mM/s\n', Vf*1.0/(Vr*KmS), v_four);
fprintf('  safe form, KmP = 1.0: v+ = %.4f, v = %+.4f mM/s (%.0f%% of correct)\n', (Vf*S/KmS)/D(1.0), v_safe, 100*v_safe/v_true);
% Initial rate from 1 mM G6P and the elementary k-2 implied by KmP = 1.0 mM
fprintf('Initial rate at 1 mM G6P = %.4f mM/s (same for both KmP values)\n', vp(1, 0, KmP));
km2_bad = (km1 + k2)/1.0; Kb = k1*k2/(km1*km2_bad);
fprintf('  KmP = 1.0 mM implies k-2 = %g mM^-1 s^-1 and k1k2/(k-1k-2) = %.4f; equilibrium G6P = %.3f, F6P = %.3f mM\n', ...
        km2_bad, Kb, 1/(1 + Kb), Kb/(1 + Kb));
