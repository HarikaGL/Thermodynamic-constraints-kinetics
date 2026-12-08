%TAB_BIBI  Main text Section 5.1, Tables 4 and 5: the five-step consistency test on a random-order
%   two-substrate enzyme A + B <=> P + Q (7 enzyme states, 9 reversible steps; illustrative constants,
%   K_eq = 60).  Prints the rate-constant table, the loop and route table and the single-constant
%   repairs of loop L1.  States: 1 E, 2 EA, 3 EB, 4 EAB, 5 EPQ, 6 EP, 7 EQ; ligands: 1 A, 2 B, 3 P, 4 Q.
%   Python twin: python/tab_bibi.py (model in python/bibi_model.py)
S = [1 2 1 0; 2 4 2 0; 1 3 2 0; 3 4 1 0; 4 5 0 0; 5 6 0 4; 6 1 0 3; 5 7 0 3; 7 1 0 4];   % from, to, bound, released
kf = [10 10 5 10 100 200 300 100 600];            % reported forward constants
kb = [100 20 250 10 50 10 10 10 10];              % reported reverse constants (k-4 = 10; consistent value 4)
sdf = [1 2 0.5 2.5 10 20 30 10 60]; sdb = [10 4 25 3 10 1 1 1 1];   % illustrative SDs
Keq = 60;
x = 100*sqrt(Keq)/(1 + sqrt(Keq));                % equilibrium from 100 uM A and B
fprintf('K_eq = %g: from 100 uM A and B, equilibrium [A] = [B] = %.1f uM, [P] = [Q] = %.1f uM; dG0 = %.1f kJ/mol (25 C)\n', ...
        Keq, 100 - x, x, -2.479*log(Keq));
m = size(S, 1); n = 7;
N = zeros(n, m); for j = 1:m, N(S(j,1), j) = -1; N(S(j,2), j) = 1; end
fprintf('Random-order enzyme: states %d, steps %d, rank N = %d, independent loops = %d\n', n, m, rank(N), m - rank(N));
pr = @(f, b, r) prod((f(abs(r))./b(abs(r))).^sign(r));
L1 = [1 2 -4 -3]; L2 = [6 7 -9 -8];
R = {[1 2 5 6 7], [1 2 5 8 9], [3 4 5 6 7], [3 4 5 8 9]};
Rname = {'A first, Q released first', 'A first, P released first', 'B first, Q released first', 'B first, P released first'};
fprintf('  Table 4 (rate constants): K = kf/kb\n');
for j = 1:m, fprintf('    step %d: %g +/- %g, %g +/- %g, K = %.3g\n', j, kf(j), sdf(j), kb(j), sdb(j), kf(j)/kb(j)); end
fprintf('  empty routes: L1 = %.3f, L2 = %.3f\n', pr(kf, kb, L1), pr(kf, kb, L2));
Ks = kf./kb;
fprintf('  partial products: K1K2 = %.3f, K3K4 = %.3f uM^-2, K5 = %.1f, K6K7 = %g, K8K9 = %g uM^2\n', ...
        Ks(1)*Ks(2), Ks(3)*Ks(4), Ks(5), Ks(6)*Ks(7), Ks(8)*Ks(9));
for i = 1:4
    fprintf('  catalytic route %-26s %s: Pi = %.1f, Pi/Keq = %.2f\n', Rname{i}, mat2str(R{i}), pr(kf, kb, R{i}), pr(kf, kb, R{i})/Keq);
end
f = pr(kf, kb, L1); sg = [1 1 -1 -1];             % sign of step j in L1
c = {[1000 1000 0 0], [10 10 0 0], [10 10 0 50]}; % [A B P Q] in uM
fprintf('  rates (s^-1) of reported constants: %s\n', sprintf('%.2f ', cellfun(@(q) bibi_rate(kf, kb, q, S), c)));
fprintf('  Table (repairs of L1): constant, new value, SD distance, L1, Pi/Keq of the four routes, rates at saturation / 10 uM / 10 uM + 50 uM Q\n');
for j = 1:4
    for dirn = 1:2
        a = kf; b = kb;
        if dirn == 1, a(j) = a(j)*f^(-sg(j)); old = kf(j); new = a(j); sd = sdf(j); nm = sprintf('k%d', j);
        else,         b(j) = b(j)*f^(sg(j));  old = kb(j); new = b(j); sd = sdb(j); nm = sprintf('k-%d', j); end
        fprintf('    %-4s %6.3g -> %6.3g (%4.1f SD)  L1 = %.3f  Pi/Keq = %s  rates = %s\n', nm, old, new, abs(new - old)/sd, ...
                pr(a, b, L1), sprintf('%.2f ', cellfun(@(r) pr(a, b, r)/Keq, R)), sprintf('%.2f ', cellfun(@(q) bibi_rate(a, b, q, S), c)));
    end
end
