%TAB_RATE_CONSTANTS  Main text, Table 1: rate, rate constant and equilibrium constant for step 1
%   (A <-> B) of the consistent triangle (Section 2), total concentration 1 mM.
%   One-way rates at the start (pure A) and at equilibrium, without and with a catalyst that
%   doubles k1 and k-1.  Python twin: python/tab_rate_constants.py
cT = 1;                                                         % mM
for f = [1 2]                                                   % catalyst factor on step 1
    k1 = 2*f; km1 = 1*f; k2 = 3; km2 = 1; k3 = 1; km3 = 6;      % s^-1
    W = [-(k1+km3) km1 k3; k1 -(km1+k2) km2; km3 k2 -(k3+km2)];  % d[A;B;C]/dt = W [A;B;C]
    x = [W(1:2, :); 1 1 1] \ [0; 0; cT];                        % equilibrium with [A]+[B]+[C] = cT
    fprintf('Step 1, catalyst factor %d: k1 = %g, k-1 = %g s^-1, K1 = k1/k-1 = %g\n', f, k1, km1, k1/km1);
    fprintf('   start (pure A): v+ = k1[A] = %.3f, v- = k-1[B] = %.3f mM/s\n', k1*cT, 0);
    fprintf('   equilibrium: [A] = %.3f, [B] = %.3f mM, [B]/[A] = %.3f; v+ = %.3f, v- = %.3f mM/s\n', ...
            x(1), x(2), x(2)/x(1), k1*x(1), km1*x(2));
end
