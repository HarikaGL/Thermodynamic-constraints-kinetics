function v = bibi_rate(kf, kb, c, S)
%BIBI_RATE  Steady-state rate per enzyme (s^-1) of the random-order two-substrate enzyme (main text, Section 5.1).
%   kf, kb: forward and reverse rate constants of the nine steps; c = [A B P Q] in uM;
%   S: step table [from to ligand_bound ligand_released], as in tab_bibi.m.  Twin: python/bibi_model.py (rate)
n = 7; M = zeros(n);
for j = 1:size(S, 1)
    a = S(j,1); b = S(j,2); f = kf(j); r = kb(j);
    if S(j,3) > 0, f = f*c(S(j,3)); end
    if S(j,4) > 0, r = r*c(S(j,4)); end
    M(a,a) = M(a,a) - f; M(b,a) = M(b,a) + f; M(b,b) = M(b,b) - r; M(a,b) = M(a,b) + r;
end
M(end,:) = 1; x = M \ [zeros(n-1, 1); 1];
v = kf(5)*x(4) - kb(5)*x(5);
end
