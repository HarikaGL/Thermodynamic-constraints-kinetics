%TAB_RAPID_EQUILIBRIUM  SI Section S4.2, Table S5: steady-state and rapid-equilibrium constants of the
%   three-step isomerase mechanism E + S <-> ES <-> EP <-> E + P (Keq = 0.50, k2 = 100 s^-1, ET = 1 uM).
%   "Exact" = steady state of the full mass-action scheme at [G6P] = 1 mM, [F6P] = 0.
%   Python twin: python/tab_rapid_equilibrium.py
rl = @(p, S, Pc) (p(1)*S/p(3) - p(2)*Pc/p(4))/(1 + S/p(3) + Pc/p(4));   % p = [Vf Vr KmS KmP]
names = {'fast binding', 'slow binding'};
sets = [1e4 3e4 3e4 1e4; 10 30 30 10];                                  % k1 k-1 k3 k-3
k2 = 100; Keq = 0.5; ET = 1e-3;
fprintf('Table: steady state (SS) versus rapid equilibrium (RE)\n');
for i = 1:2
    c = sets(i, :); k1 = c(1); km1 = c(2); k3 = c(3); km3 = c(4);
    km2 = k1*k2*k3/(km1*Keq*km3);  D = k2 + km2 + k3;
    ss = [k2*k3*ET/D, km1*km2*ET/D, (km1*km2 + km1*k3 + k2*k3)/(k1*D), (km1*km2 + km1*k3 + k2*k3)/(km3*D)];
    re = [k2*ET, km2*ET, km1/k1, k3/km3];
    A = [-k1*1, km1, k3; k1*1, -(km1 + k2), km2; 1 1 1];  x = A \ [0; 0; ET];
    vexact = k2*x(2) - km2*x(3);
    fprintf('  %s: k-2 = %g s^-1\n', names{i}, km2);
    fprintf('    SS: Vf = %.3g, Vr = %.3g mM/s, KmS = %.1f, KmP = %.1f mM, Haldane %.3f, v(F6P=0) = %.3g, v(F6P=0.5) = %.1g\n', ...
            ss, ss(1)*ss(4)/(ss(2)*ss(3)), rl(ss, 1, 0), rl(ss, 1, 0.5));
    fprintf('    RE: Vf = %.3g, Vr = %.3g mM/s, KmS = %.1f, KmP = %.1f mM, Haldane %.3f, v(F6P=0) = %.3g, v(F6P=0.5) = %.1g\n', ...
            re, re(1)*re(4)/(re(2)*re(3)), rl(re, 1, 0), rl(re, 1, 0.5));
    fprintf('    exact v(F6P=0) = %.3g mM/s\n', vexact);
end
