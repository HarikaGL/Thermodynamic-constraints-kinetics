%TAB_SUBSTRATE_CYCLE  SI Section S5.2, Table S8: steady state of the substrate cycle X <-> Y (kinase and
%   phosphatase, Haldane-consistent rate laws, K_k = K_p = sqrt(Gamma)) for different activity ratios.
%   XT = 1 mM, Km = 0.05 mM, KP = 5 mM, Vp = 1 mM/s.  Python twin: python/tab_substrate_cycle.py
Xt = 1; Km = 0.05; KP = 5; Vp = 1;
fprintf('Table: substrate cycle\n');
for lnG = [0 21.3]
    Kk = exp(lnG/2); Kp = Kk;
    for r = [0.5 0.9 1 1.1 2]
        Vk = r*Vp;
        vk = @(X, Y) Vk/Km*(X - Y/Kk)./(1 + X/Km + Y/KP);
        vp = @(X, Y) Vp/Km*(Y - X/Kp)./(1 + Y/Km + X/KP);
        Y = fzero(@(Y) vk(Xt - Y, Y) - vp(Xt - Y, Y), [1e-14, Xt - 1e-14], optimset('TolX', 1e-15));
        J = vk(Xt - Y, Y); if abs(J) < 1e-12, J = 0; end           % no circulation at Gamma = 1 (round-off)
        fprintf('  ln Gamma = %4.1f  Vk/Vp = %.1f  [Y]/XT = %.3f  cycle flux = %.2f mM/s\n', lnG, r, Y/Xt, J);
    end
end
