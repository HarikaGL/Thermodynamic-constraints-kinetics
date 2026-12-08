%TAB_ERYTHROCYTE_DG  Main text Box 1 and Section 4; SI Tables S7 and S12: free energies at the steady-state
%   concentrations of human erythrocytes (37 degC, 25 degC standard values), the cycle ratio of the
%   hexokinase/glucose-6-phosphatase loop and the equilibrium point of each enzyme.
%   dG = dG0' + RT ln Q, concentrations in M.  Python twin: python/tab_erythrocyte_dG.py
P = project_setup(); RT37 = P.RT37; RT25 = P.RT25;
c = struct('Glc', 5.0, 'G6P', 0.083, 'F6P', 0.014, 'FBP', 0.031, 'ATP', 1.85, 'ADP', 0.14, 'Pi', 1.0);   % mM
m = @(x) x*1e-3;                                                  % mM -> M
dG = @(g0, Q) g0 + RT37*log(Q);
dGATP = dG(-30.5, m(c.ADP)*m(c.Pi)/m(c.ATP));
fprintf('Table: erythrocyte, 37 C\n');
fprintf('  dG of ATP hydrolysis = %.1f kJ/mol; Gamma = %.2g (ln Gamma = %.1f)\n', dGATP, exp(-dGATP/RT37), -dGATP/RT37);
fprintf('  dG hexokinase = %.1f, glucose-6-phosphatase = %.1f kJ/mol\n', ...
        dG(-16.7, m(c.G6P)*m(c.ADP)/(m(c.Glc)*m(c.ATP))), dG(-13.8, m(c.Glc)*m(c.Pi)/m(c.G6P)));
fprintf('  dG phosphofructokinase-1 = %.1f, fructose-1,6-bisphosphatase = %.1f kJ/mol\n', ...
        dG(-14.2, m(c.FBP)*m(c.ADP)/(m(c.F6P)*m(c.ATP))), dG(-16.3, m(c.F6P)*m(c.Pi)/m(c.FBP)));
KHK = exp(16.7/RT37)*c.ATP/c.ADP;  KG6 = exp(13.8/RT37)/m(c.Pi);
fprintf('  apparent K''_HK = %.2g, K''_G6Pase = %.2g, product = %.2g\n', KHK, KG6, KHK*KG6);
% Where each enzyme would stop (SI Table S12, Figure S3)
r = c.G6P/c.Glc;                                                  % actual [G6P]/[Glc]
KATP = exp(30.5/RT37);                                            % M
fprintf('Table: equilibrium points of the hexokinase/glucose-6-phosphatase loop, 37 C\n');
fprintf('  K_ATP = %.2g M; cell [ATP]/([ADP][Pi]) = %.2g /M; equilibrium value 1/K_ATP = %.2g /M\n', ...
        KATP, m(c.ATP)/(m(c.ADP)*m(c.Pi)), 1/KATP);
fprintf('  HK stops at [G6P]/[Glc] = %.2g; G6Pase stops at [G6P]/[Glc] = %.2g; ratio of the two = %.2g\n', ...
        KHK, 1/KG6, KHK*KG6);
fprintf('  actual [G6P]/[Glc] = %.3f ([Glc]/[G6P] = %.1f)\n', r, 1/r);
fprintf('  dG_HK = RT ln(Q/K'') = %.1f, dG_G6Pase = %.1f, sum = %.1f kJ/mol (dG_ATP = %.1f)\n', ...
        RT37*log(r/KHK), RT37*log((1/r)/KG6), RT37*log(r/KHK) + RT37*log((1/r)/KG6), dGATP);
% Box 1: one turn of the hexokinase/glucose-6-phosphatase cycle
fprintf('Box 1: one turn of the HK/G6Pase cycle, 37 C (25 C standard values)\n');
fprintf('  standard K at 25 C: HK %.0f, G6Pase %.0f, ATP hydrolysis %.3g (product %.3g)\n', ...
        exp(16.7/RT25), exp(13.8/RT25), exp(30.5/RT25), exp(16.7/RT25)*exp(13.8/RT25));
QHK = m(c.G6P)*m(c.ADP)/(m(c.Glc)*m(c.ATP)); QG6 = m(c.Glc)*m(c.Pi)/m(c.G6P); QATP = m(c.ADP)*m(c.Pi)/m(c.ATP);
fprintf('  HK:     Q = %.3g, RT ln Q = %.1f, dG = %.1f kJ/mol (reverse %.1f)\n', QHK, RT37*log(QHK), dG(-16.7, QHK), -dG(-16.7, QHK));
fprintf('  G6Pase: Q = %.3g, RT ln Q = %.1f, dG = %.1f kJ/mol\n', QG6, RT37*log(QG6), dG(-13.8, QG6));
fprintf('  turn:   Q = %.3g, RT ln Q = %.1f, dG = %.1f kJ/mol; stops when Q = exp(30.5/RT) = %.2g M; Gamma = %.2g\n', ...
        QATP, RT37*log(QATP), dG(-30.5, QATP), exp(30.5/RT37), exp(-dG(-30.5, QATP)/RT37));
