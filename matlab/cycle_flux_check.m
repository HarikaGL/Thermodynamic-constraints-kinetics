%CYCLE_FLUX_CHECK  SI Section S3: one-way cycle fluxes J+ and J- of the triangle A <-> B <-> C <-> A, three ways
%   (per unit total concentration C_T):
%     1. King-Altman: J+ = k1k2k3/D, J- = k-1k-2k-3/D;
%     2. excursions:  J+ = k1[A] q_B, J- = k-3[A] r_C, with q_B = k2k3/D_A and r_C = k-1k-2/D_A;
%     3. a stochastic (Gillespie) simulation of one molecule that counts completed forward and backward turns.
%   The simulation uses the Mersenne Twister with seed 1 (rng(1, 'twister'), the same generator and seeding as numpy
%   RandomState(1)) and draws the uniform numbers in the same order, so MATLAB and Python give identical simulated values.
%   Python twin: python/cycle_flux_check.py
labels = {'consistent (k-3 = 6 s^-1)', 'inconsistent (k-3 = 3 s^-1)'};
km3s = [6 3];
for i = 1:2
    k1 = 2; km1 = 1; k2 = 3; km2 = 1; k3 = 1; km3 = km3s(i);
    DA = k2*k3 + km1*k3 + km1*km2; DB = k3*k1 + km2*k1 + km2*km3; DC = k1*k2 + km3*k2 + km3*km1; D = DA + DB + DC;
    A = DA/D; qB = k2*k3/DA; rC = km1*km2/DA;
    [sp, sm] = simulate_turns([k1 km1 k2 km2 k3 km3], 2e5, 1);
    fprintf('%s: D = %g s^-2\n', labels{i}, D);
    fprintf('  King-Altman  J+ = %.4f  J- = %.4f s^-1\n', k1*k2*k3/D, km1*km2*km3/D);
    fprintf('  excursions   J+ = k1[A]qB = %.4f  J- = k-3[A]rC = %.4f s^-1  (qB = %.3f, rC = %.3f)\n', k1*A*qB, km3*A*rC, qB, rC);
    fprintf('  simulation   J+ = %.4f  J- = %.4f s^-1  (one molecule, 2e5 s, seed 1)\n', sp, sm);
end

function [fp, fm] = simulate_turns(k, T, seed)
% Gillespie walk of one molecule; a turn is counted when the net winding reaches +3 or -3 steps.
rng(seed, 'twister');
to  = [2 3; 3 1; 1 2];                        % from A: to B (fwd), to C (bwd); from B: C, A; from C: A, B
rt  = [k(1) k(6); k(3) k(2); k(5) k(4)];     % matching rate constants
s = 1; t = 0; w = 0; fwd = 0; bwd = 0;
while t < T
    tot = rt(s, 1) + rt(s, 2);
    t = t - log(rand)/tot;                   % waiting time, exponential with rate tot
    if rand*tot < rt(s, 1), s = to(s, 1); w = w + 1; else, s = to(s, 2); w = w - 1; end
    if w == 3, fwd = fwd + 1; w = 0; elseif w == -3, bwd = bwd + 1; w = 0; end
end
fp = fwd/T; fm = bwd/T;
end
