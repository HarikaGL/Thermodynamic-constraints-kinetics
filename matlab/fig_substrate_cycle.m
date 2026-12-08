%FIG_SUBSTRATE_CYCLE  SI Section S5.2, Figure S2: substrate cycle with Haldane-consistent rate laws.
%   (a) steady-state fraction phosphorylated against Vk/Vp; (b) cycle flux = ATP turnover.
%   Writes output/matlab/figures/fig_substrate_cycle.pdf.  Python twin: python/fig_substrate_cycle.py
Xt = 1; Km = 0.05; KP = 5; Vp = 1;
rs = logspace(log10(0.2), log10(5), 120); lnGs = [0 4 8 21.3];
figure('Visible', 'off', 'Position', [100 100 900 320]);
for g = lnGs
    Kk = exp(g/2); Kp = Kk; Yf = zeros(size(rs)); Jc = Yf;
    for j = 1:numel(rs)
        Vk = rs(j)*Vp;
        vk = @(X, Y) Vk/Km*(X - Y/Kk)./(1 + X/Km + Y/KP);
        vp = @(X, Y) Vp/Km*(Y - X/Kp)./(1 + Y/Km + X/KP);
        Y = fzero(@(Y) vk(Xt - Y, Y) - vp(Xt - Y, Y), [1e-14, Xt - 1e-14], optimset('TolX', 1e-15));
        Yf(j) = Y/Xt; Jc(j) = vk(Xt - Y, Y);
    end
    subplot(1, 2, 1); semilogx(rs, Yf); hold on; subplot(1, 2, 2); semilogx(rs, Jc); hold on;
end
subplot(1, 2, 1); xlabel('V_k/V_p'); ylabel('[Y]/X_T'); title('a  steady state');
legend('\Gamma = 1', 'ln \Gamma = 4', 'ln \Gamma = 8', '\Gamma = 1.8\times10^9', 'Location', 'northwest');
subplot(1, 2, 2); xlabel('V_k/V_p'); ylabel('cycle flux (mM s^{-1})'); title('b  cycle flux = ATP turnover');
save_figure(gcf, 'fig_substrate_cycle');
