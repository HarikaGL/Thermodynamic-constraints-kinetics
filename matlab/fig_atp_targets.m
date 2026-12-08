%FIG_ATP_TARGETS  SI Section S7.2, Figure S3: each enzyme of the hexokinase/glucose-6-phosphatase loop has its
%   own equilibrium point for [G6P]/[Glc] (cofactors absorbed).  (a) erythrocyte concentrations, 37 degC;
%   (b) ATP, ADP and Pi at equilibrium.  Writes output/matlab/figures/fig_atp_targets.pdf.
%   Python twin: python/fig_atp_targets.py (its PDF is the one printed in the SI)
Pc = project_setup(); RT37 = Pc.RT37;
Glc = 5.0e-3; G6P = 0.083e-3; ATP = 1.85e-3; ADP = 0.14e-3; Pi = 1.0e-3;          % M
K_HK = exp(16.7/RT37); K_G6 = exp(13.8/RT37); K_ATP = exp(30.5/RT37); r = G6P/Glc;
blue = [42 120 214]/255; orange = [235 104 52]/255;
cases = {ATP/ADP, 'a  cell (\Gamma = 1.8\times10^9)'; Pi/K_ATP, 'b  ATP, ADP and P_i at equilibrium (\Gamma = 1)'};
figure('Visible', 'off', 'Position', [100 100 760 560]);
for i = 1:2
  tHK = K_HK*cases{i,1}; tG6 = Pi/K_G6;
  subplot(2, 1, i); hold on; plot([-7.5 5], [0 0], 'Color', [0.6 0.6 0.6]);
  plot(log10(tHK), 0, 'o', 'MarkerFaceColor', blue, 'MarkerEdgeColor', blue, 'MarkerSize', 8);
  plot(log10(tG6), 0, 's', 'MarkerEdgeColor', orange, 'LineWidth', 1.5, 'MarkerSize', 9);
  plot(log10(r), 0, 'kv', 'MarkerFaceColor', 'k', 'MarkerSize', 8);
  text(log10(r), 0.35, sprintf('cell: %.3f', r), 'HorizontalAlignment', 'center');
  if abs(log10(tHK/tG6)) > 1
    text(log10(tHK), 0.45, sprintf('hexokinase stops: %.1e', tHK), 'HorizontalAlignment', 'center', 'Color', blue);
    text(log10(tG6), 0.45, sprintf('G6Pase stops: %.1e', tG6), 'HorizontalAlignment', 'center', 'Color', orange);
    plot(log10(r) + [0.1 2.4], [-0.45 -0.45], 'Color', blue, 'LineWidth', 1.5); plot(log10(r) + 2.4, -0.45, '>', 'Color', blue, 'MarkerFaceColor', blue);
    plot(log10(r) - [0.1 2.4], [-0.45 -0.45], 'Color', orange, 'LineWidth', 1.5); plot(log10(r) - 2.4, -0.45, '<', 'Color', orange, 'MarkerFaceColor', orange);
    text(log10(r) + 1.2, -1.0, sprintf('\\DeltaG_{HK} = %.1f', RT37*log(r/tHK)), 'HorizontalAlignment', 'center', 'Color', blue);
    text(log10(r) - 1.2, -1.0, sprintf('\\DeltaG_{G6Pase} = %.1f', RT37*log(tG6/r)), 'HorizontalAlignment', 'center', 'Color', orange);
    text((log10(tHK) + log10(tG6))/2, 1.1, sprintf('ratio of stopping points = %.2g = \\Gamma', tHK/tG6), 'HorizontalAlignment', 'center');
  else
    text(log10(tHK), 0.45, sprintf('both stop at %.1e', tHK), 'HorizontalAlignment', 'center');
    plot([log10(r) - 0.1, log10(tG6) + 0.2], [-0.45 -0.45], 'Color', orange, 'LineWidth', 1.5); plot(log10(tG6) + 0.2, -0.45, '<', 'Color', orange, 'MarkerFaceColor', orange);
    text(log10(r) - 1.8, -1.0, 'only the phosphatase is downhill', 'HorizontalAlignment', 'center', 'Color', orange);
  end
  xlim([-7.5 5]); ylim([-1.6 1.5]); set(gca, 'YTick', []); xlabel('log_{10}([G6P]/[Glc])'); title(cases{i,2});
end
fprintf('fig_atp_targets: K_HK = %.0f, K_G6Pase = %.0f M, K_ATP = %.3g M (37 C)\n', K_HK, K_G6, K_ATP);
save_figure(gcf, 'fig_atp_targets');
