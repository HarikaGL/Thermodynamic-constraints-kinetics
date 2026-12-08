%FIG_TRIANGLE  Main text Figure 3: the triangle A <-> B <-> C <-> A started from pure A.  (a) consistent
%   constants relax to equilibrium; (b) with k-3 halved (Gamma = 2) the concentrations become constant, but
%   (c) a net flux J = 0.100 s^-1 keeps circulating.  Writes output/matlab/figures/fig_triangle.pdf.
%   Python twin: python/fig_triangle.py (its PDF is the one printed in the article)
k1 = 2; km1 = 1; k2 = 3; km2 = 1; k3 = 1;
figure('Visible', 'off', 'Position', [100 100 1000 300]);
t = linspace(0, 3, 300); col = {'b', 'r'};
for i = 1:2
    km3 = 6/i;                                   % 6 (Gamma = 1) or 3 (Gamma = 2)
    A = [-(k1 + km3), km1, k3; k1, -(km1 + k2), km2; km3, k2, -(k3 + km2)];
    Y = zeros(3, numel(t)); for j = 1:numel(t), Y(:, j) = expm(A*t(j))*[1; 0; 0]; end
    subplot(1, 3, i); plot(t, Y', 'LineWidth', 1.2); ylim([0 1.02]);
    xlabel('time (s)'); ylabel('fraction'); legend('A', 'B', 'C');
    title(sprintf('k_{-3} = %g s^{-1}, \\Gamma = %g', km3, k1*k2*k3/(km1*km2*km3)));
    subplot(1, 3, 3); hold on; plot(t, k1*Y(1, :) - km1*Y(2, :), col{i}, 'LineWidth', 1.2);
end
subplot(1, 3, 3); plot([0 3], [0.1 0.1], 'k:'); ylim([-0.05 1]);
xlabel('time (s)'); ylabel('net rate v_1 (s^{-1})'); legend('\Gamma = 1', '\Gamma = 2', 'J = 0.100 s^{-1}');
title('net rate around the loop');
save_figure(gcf, 'fig_triangle');
