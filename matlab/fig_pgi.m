%FIG_PGI  SI Section S7.1: the Haldane relation for phosphoglucose isomerase.  (a) rate law at 1 mM G6P with a
%   consistent and an inconsistent K_mP; (b) relaxation from 1 mM G6P to 0.333 mM (consistent) or 0.143 mM F6P.
%   Writes output/matlab/figures/fig_pgi.pdf.  Python twin: python/fig_pgi.py
Keq = 0.50; k1 = 100; km1 = 200; k2 = 100; ET = 1e-3; km2 = k1*k2/(km1*Keq);
KmS = (km1 + k2)/k1; KmP = (km1 + k2)/km2; Vf = k2*ET; Vr = km1*ET;
v = @(S, P, KmP_) (Vf*S/KmS - Vr*P/KmP_)./(1 + S/KmS + P/KmP_);
P = linspace(0, 1.5, 200);
figure('Visible', 'off', 'Position', [100 100 800 300]);
subplot(1, 2, 1); plot(P, v(1, P, KmP), 'b', P, v(1, P, 1.0), 'r--', [0 1.5], [0 0], 'k:', [0.5 0.5], [-0.03 0.03], 'k:');
xlabel('[F6P] (mM), [G6P] = 1 mM'); ylabel('v (mM s^{-1})'); legend('K_{mP} = 3.0 mM', 'K_{mP} = 1.0 mM'); title('a  rate law');
subplot(1, 2, 2); hold on;
for KmP_ = [KmP 1.0]
    [t, y] = ode45(@(t, y) [-1; 1]*v(y(1), y(2), KmP_), [0 150], [1; 0]); plot(t, y(:, 2));
end
xlabel('time (s)'); ylabel('[F6P] (mM)'); legend('consistent: 0.333 mM', 'inconsistent: 0.143 mM'); title('b  relaxation from 1 mM G6P');
save_figure(gcf, 'fig_pgi');
