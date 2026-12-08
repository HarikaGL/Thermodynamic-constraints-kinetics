%TAB_DETAILED_BALANCE  Main text, Table 2 and eqs 8-9 (SI Table S3): the triangle at its steady state.
%   For k-3 = 6 s^-1 (Gamma = 1) and k-3 = 3 s^-1 (Gamma = 2): steady-state fractions, forward and
%   reverse rate of each step, the King-Altman sums (Sigma), the one-way cycle fluxes J+ and J-,
%   global balance of A, and whether one state can balance all three steps.
%   Python twin: python/tab_detailed_balance.py
k1 = 2; km1 = 1; k2 = 3; km2 = 1; k3 = 1;
fprintf('Table: detailed balance vs Wegscheider (rates in s^-1 per unit total concentration)\n');
for km3 = [6 3]
    W = [-(k1+km3) km1 k3; k1 -(km1+k2) km2; km3 k2 -(k3+km2)];   % d[x]/dt = W x, x = [A;B;C]
    x = [W(1:2, :); 1 1 1] \ [0; 0; 1];
    A = x(1); B = x(2); C = x(3);
    fprintf(' k-3 = %g: fractions %.3f %.3f %.3f; Gamma = %g\n', km3, A, B, C, k1*k2*k3/(km1*km2*km3));
    fprintf('   A<->B %.3f / %.3f   B<->C %.3f / %.3f   C<->A %.3f / %.3f   (net %.3f %.3f %.3f)\n', ...
            k1*A, km1*B, k2*B, km2*C, k3*C, km3*A, abs([k1*A-km1*B, k2*B-km2*C, k3*C-km3*A]));
    nA = k2*k3 + km1*k3 + km1*km2; nB = k3*k1 + km2*k1 + km2*km3; nC = k1*k2 + km3*k2 + km3*km1;
    D = nA + nB + nC;                                              % Sigma: sum of the King-Altman products
    fprintf('   Sigma = %g + %g + %g = %g s^-2; [A],[B],[C] = %.3f %.3f %.3f (King-Altman)\n', nA, nB, nC, D, nA/D, nB/D, nC/D);
    fprintf('   cycle balance: J+ = %.3f, J- = %.3f (per unit total conc.); k1k2k3 = %g, k-1k-2k-3 = %g s^-3\n', ...
            k1*k2*k3/D, km1*km2*km3/D, k1*k2*k3, km1*km2*km3);
    fprintf('   global balance of A: removed %.3f, formed %.3f\n', (k1+km3)*A, km1*B + k3*C);
    K1 = k1/km1; K2 = k2/km2; K3 = k3/km3;                         % balance steps 1 and 2, then test step 3
    if abs(1/(K1*K2) - K3) < 1e-12, msg = 'step 3 balanced automatically'; else, msg = 'no state balances all three steps'; end
    fprintf('   steps 1,2 balanced => [A]/[C] = %.4f; step 3 needs [A]/[C] = K3 = %.4f -> %s\n', 1/(K1*K2), K3, msg);
end
