%PROBLEMS  SI Section S1: numerical answers to Problems 1-10, in the order of the SI.
%   RT = 2.479 kJ/mol at 25 degC and 2.579 kJ/mol at 37 degC (computed from R).  Python twin: python/problems.py
P = project_setup(); RT25 = P.RT25; RT37 = P.RT37;
tri = @(k1, km1, k2, km2, k3, km3) [-(k1+km3) km1 k3; k1 -(km1+k2) km2; 1 1 1] \ [0; 0; 1];
% P1: detailed balance or only global balance?
k1 = 1; km1 = 2; k2 = 2; km2 = 1; k3 = 3; km3 = 1;
x = tri(k1, km1, k2, km2, k3, km3); A = x(1); B = x(2); C = x(3);
fprintf('P1: fractions %.3f %.3f %.3f; removal of A %.3f, formation %.3f\n', A, B, C, (k1+km3)*A, km1*B + k3*C);
fprintf('    A<->B %.3f / %.3f, B<->C %.3f / %.3f, C<->A %.3f / %.3f; J = %.3f; Gamma = %g\n', ...
        k1*A, km1*B, k2*B, km2*C, k3*C, km3*A, k1*A - km1*B, k1*k2*k3/(km1*km2*km3));
% P2: close the triangle of the main text with k3 = 2
k1 = 2; km1 = 1; k2 = 3; km2 = 1; k3 = 2; km3 = k1*k2*k3/(km1*km2);
x = tri(k1, km1, k2, km2, k3, km3);
fprintf('P2: k-3 = %g s^-1; equilibrium fractions %.3f %.3f %.3f\n', km3, x);
% P3: square with a diagonal, K1 = 2, K2 = 3, K3 = 4
K1 = 2; K2 = 3; K3 = 4; K5 = K1*K2; K4 = 1/(K5*K3);
fprintf('P3: 5 reactions, rank 3 -> 2 independent loops; K5 = %g, K4 = %.3f; outer loop K1K2K3K4 = %g\n', K5, K4, K1*K2*K3*K4);
% P4: one-way cycle fluxes for the triangle of P1
k1 = 1; km1 = 2; k2 = 2; km2 = 1; k3 = 3; km3 = 1;
DA = k2*k3 + km1*k3 + km1*km2; DB = k3*k1 + km2*k1 + km2*km3; DC = k1*k2 + km3*k2 + km3*km1; D = DA + DB + DC;
fprintf('P4: D_A = %g, D_B = %g, D_C = %g, D = %g; J+ = %.3f, J- = %.3f, J = %.3f, J+/J- = %g\n', ...
        DA, DB, DC, D, k1*k2*k3/D, km1*km2*km3/D, (k1*k2*k3 - km1*km2*km3)/D, k1*k2*k3/(km1*km2*km3));
% P5: Haldane from detailed balance alone (numerical check with the PGI constants of the main text)
k1 = 100; km1 = 200; k2 = 100; km2 = 100; ET = 1e-3;
KmS = (km1 + k2)/k1; KmP = (km1 + k2)/km2; Vf = k2*ET; Vr = km1*ET;
fprintf('P5: k1k2/(k-1k-2) = %.3f = Vf KmP/(Vr KmS) = %.3f\n', k1*k2/(km1*km2), Vf*KmP/(Vr*KmS));
% P6: fumarase, dG0' = -3.8 kJ/mol
Keq = exp(3.8/RT25); Vf = 100; KmS = 5; KmP = 25;
fprintf('P6: Keq = %.2f; Vr = Vf KmP/(Keq KmS) = %.0f uM/s\n', Keq, Vf*KmP/(Keq*KmS));
% P7: random-order enzyme with one product: (1) E+A, (2) EA+B, (3) E+B, (4) EB+A, (5) EAB -> E+P
kf = [10 5 2 10 50]; kb = [20 5 8];
K = kf(1:3)./kb; K4 = K(1)*K(2)/K(3); km4 = kf(4)/K4; Keq = 100; K5 = Keq/(K(1)*K(2)); km5 = kf(5)/K5;
fprintf(['P7: K1 = %g, K2 = %g, K3 = %g uM^-1; 5 - 4 + 1 = 2 loops; Wegscheider: K4 = %g uM^-1, k-4 = %g s^-1; ' ...
         'Haldane: K5 = %g uM, k-5 = %g uM^-1 s^-1\n'], K, K4, km4, K5, km5);
K4w = kf(4)/10;
fprintf('    with k-4 = 10: empty route K1K2/(K3K4) = %g; Keq via EA = %g, via EB = %g uM^-1\n', ...
        K(1)*K(2)/(K(3)*K4w), K(1)*K(2)*K5, K(3)*K4w*K5);
% P8: cellular drive, [ATP] = 3.0, [ADP] = 0.30, [Pi] = 3.0 mM, 37 degC
Q = 0.30e-3*3.0e-3/3.0e-3; dG = -30.5 + RT37*log(Q);
fprintf('P8: Q = %.2g M; dG = %.1f kJ/mol; ln Gamma = %.1f; Gamma = %.2g\n', Q, dG, -dG/RT37, exp(-dG/RT37));
% P9: diagnosing an upper-glycolysis model (erythrocyte cofactors, 37 degC)
ATP = 1.85e-3; ADP = 0.14e-3; Pi = 1.0e-3;
KPFK = exp(14.2/RT37)*ATP/ADP; KFBP = exp(16.3/RT37)/Pi;
fprintf('P9: loop product 3.25e3 x 5.6e6 = %.2g, required %.2g; textbook K''_PFK = %.3g, K''_FBPase = %.2g\n', ...
        3.25e3*5.6e6, exp(30.5/RT37)*ATP/(ADP*Pi), KPFK, KFBP);
% P10: liver-like concentrations (illustrative), 37 degC
Glc = 8.0e-3; G6P = 0.20e-3; ATP = 3.0e-3; ADP = 0.30e-3; Pi = 3.0e-3;
KHK = exp(16.7/RT37)*ATP/ADP; tG6 = Pi/exp(13.8/RT37); r = G6P/Glc;
dH = RT37*log(r/KHK); dP = RT37*log(tG6/r); dATP = -30.5 + RT37*log(ADP*Pi/ATP);
fprintf('P10: HK stops at %.2g, G6Pase stops at %.2g, cell %.3f; dG_HK = %.1f, dG_G6Pase = %.1f, sum = %.1f, dG_ATP = %.1f kJ/mol; Gamma = %.2g\n', ...
        KHK, tG6, r, dH, dP, dH + dP, dATP, KHK/tG6);
