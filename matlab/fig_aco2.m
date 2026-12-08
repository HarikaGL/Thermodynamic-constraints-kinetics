function fig_aco2
%FIG_ACO2  Main text Figure 9: human aconitase (ACO2) in the open citric acid cycle; all three rules.
%   (a) sealed flask, 500 uM citrate, 10 uM enzyme: free C, A, I relax to 90.9 : 2.9 : 6.2 (Krebs 1953);
%   (b) open circuit (citrate supplied at 5 uM/s; IDH and export): net flux of each step;
%   (c) Haldane test on the raw data of Mansilla et al. (2023, Fig. 1); (d) one wrong constant, sealed.
%   Model in aco2_model.m; raw data read by read_mansilla.m.  Writes output/matlab/figures/fig_aco2.pdf.
%   Python twin: python/fig_aco2.py (its PDF is the one printed in the article)
P = project_setup(); M = aco2_model();
cC = [31 78 121]/255; cA = [123 63 160]/255; cI = [27 158 119]/255; fwd = [42 120 214]/255; rev = [235 104 52]/255;
k = M.kset(struct()); y0 = M.y0_sealed(); opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-14);
fig = figure('Visible', 'off', 'Units', 'inches', 'Position', [1 1 7.0 5.4]);
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
% (a) sealed flask
t = logspace(-3, 2, 400);
[~, Y] = ode15s(@(t, y) rhs(M, y, k, 0, 0, 0), [0 t], y0, opts); Y = Y(2:end, :);
ax = nexttile(tl); semilogx(ax, t, Y(:,1)*1e3, 'Color', cC, 'LineWidth', 1.4); hold(ax, 'on');
semilogx(ax, t, 10*Y(:,2)*1e3, 'Color', cA, 'LineWidth', 1.4); semilogx(ax, t, 10*Y(:,3)*1e3, 'Color', cI, 'LineWidth', 1.4);
xlim(ax, [1e-3 100]); xlabel(ax, 'time (s)'); ylabel(ax, 'free concentration (\muM)');
text(ax, 1.0, 375, 'every step balanced', 'FontSize', 7);
legend(ax, {'citrate', 'cis-aconitate \times 10', 'isocitrate \times 10'}, 'Location', 'west', 'Box', 'off', 'FontSize', 7);
title(ax, 'a  sealed: 90.9 : 2.9 : 6.2', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.02 0]);
% (b) open circuit
y = M.simulate(k, y0, 3e4, M.JCS, 0.2, M.KEXP); v = M.rates(k, y)*1e3;
ax = nexttile(tl); hold(ax, 'on');
for i = 1:7
    c = fwd; if v(i) < 0, c = rev; end
    patch(ax, [i-0.4 i+0.4 i+0.4 i-0.4], [0 0 v(i) v(i)], c, 'EdgeColor', 'none');
    text(ax, i, v(i) + sign(v(i))*0.35, sprintf('%.2f', v(i)), 'HorizontalAlignment', 'center', 'FontSize', 7);
end
plot(ax, [0.4 7.6], [0 0], 'k');
set(ax, 'XTick', 1:7, 'XTickLabel', {'1 C in', '2 C\rightarrowA_c', '3 flip', '4 A_i\rightarrowI', '5 I out', '6 A out', '7 A out'}, ...
    'XTickLabelRotation', 30, 'FontSize', 7);
xlim(ax, [0.4 7.6]); ylim(ax, [-4.2 5.2]); ylabel(ax, 'net step flux (\muM s^{-1})');
title(ax, 'b  open circuit: route via free A', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.02 0]);
% (c) Haldane test on the raw data
[sub, S_all, v_all] = read_mansilla(fullfile(P.data, 'mansilla2023_figure1.csv'));
m = strcmp(sub, 'cis-Aconitate'); S = S_all(m); r = v_all(m);
h = M.haldane_test(10.7, 3000, 140); req = h.req; kcat = 23.8; s = linspace(0, 52, 200);
ax = nexttile(tl); plot(ax, S, r, 'o', 'Color', rev, 'MarkerFaceColor', rev, 'MarkerSize', 3.5); hold(ax, 'on');
plot(ax, s, kcat*0.020*s./(7.9 + s), 'Color', rev, 'LineWidth', 1.2);
plot(ax, s, kcat*0.020*s./(kcat/req*1e3 + s), 'Color', fwd, 'LineWidth', 1.4);
ylim(ax, [0 0.62]); xlabel(ax, 'cis-aconitate (\muM)'); ylabel(ax, 'rate of cis-aconitate use (\muM s^{-1})');
legend(ax, {'measured (Mansilla et al. 2023, Fig. 1)', 'their fit: K_m 7.9 \muM, k_{cat}/K_m 3000', ...
            sprintf('Haldane-consistent: k_{cat}/K_m %.0f (K_m %.1f \\muM)', req, kcat/req*1e3)}, ...
       'Location', 'northwest', 'Box', 'off', 'FontSize', 7);
title(ax, 'c  Haldane test on the raw data', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.02 0]);
% (d) one wrong constant, sealed
ax = nexttile(tl); hold(ax, 'on');
mults = {struct('km6', 5, 'km7', 5), struct('km6', 5)}; cols = {fwd, rev}; t = linspace(0, 20, 400);
for i = 1:2
    kk = M.kset(mults{i}); [~, Y] = ode15s(@(t, y) rhs(M, y, kk, 0, 0, 0), t, y0, opts);
    fl = zeros(numel(t), 1); for j = 1:numel(t), vv = M.rates(kk, Y(j, :)'); fl(j) = vv(3)*1e3; end
    plot(ax, t, fl, 'Color', cols{i}, 'LineWidth', 1.4);
end
plot(ax, [0 20], [0 0], 'k'); ylim(ax, [-1 17.5]); xlabel(ax, 'time (s)'); ylabel(ax, 'net flip flux, step 3 (\muM s^{-1})');
legend(ax, {'Haldane violated: K_d(A) 5\times smaller, both orientations', 'Wegscheider violated: citrate orientation only'}, ...
       'Location', 'northeast', 'Box', 'off', 'FontSize', 7);
text(ax, 3, 5.0, {'sealed: 9.6 \muM s^{-1} circulates', 'E+A \rightarrow E\cdotA_c \rightarrow E\cdotA_i \rightarrow E+A'}, 'FontSize', 7, 'Color', rev);
text(ax, 6, 1.6, {'sealed: comes to rest, but at', 'cis-aconitate 0.6% (not 2.9%)'}, 'FontSize', 7, 'Color', fwd);
title(ax, 'd  one wrong constant', 'HorizontalAlignment', 'left', 'Units', 'normalized', 'Position', [0 1.02 0]);
fprintf('fig_aco2: open-circuit net step fluxes (uM/s) %s; required kcat/Km %.1f\n', ...
        strjoin(arrayfun(@(x) sprintf('%.2f', x), v', 'UniformOutput', false), ' '), req);
save_figure(fig, 'fig_aco2');
end

function d = rhs(M, y, k, JCS, kIDH, kexp)
v = M.rates(k, y);
d = [JCS - kexp*y(1) - v(1); v(6) + v(7); v(5) - kIDH*y(3); -v(1) + v(5) + v(6) + v(7); v(1) - v(2); ...
     v(2) - v(3) - v(6); v(3) - v(4) - v(7); v(4) - v(5)];
end
