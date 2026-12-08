%FIG_KING_ALTMAN  SI Section S3, Figure S1 and Table S4: the King-Altman diagram for the triangle
%   A <-> B <-> C <-> A.  Prints the directed spanning trees, the weights D_A, D_B, D_C (checked against
%   Kirchhoff's matrix-tree theorem: D_X = det of -W with the row and column of X removed), the steady-state
%   fractions and the one-way cycle fluxes J+ and J- for both sets of main text Section 2; draws the nine
%   directed trees.  Writes output/matlab/figures/fig_king_altman.pdf.
%   Python twin: python/fig_king_altman.py (its PDF, which also shows the network and the cycles, is printed in the SI)
names = {'consistent (k-3 = 6)', 'inconsistent (k-3 = 3)'};
sets  = [2 1 3 1 1 6; 2 1 3 1 1 3];                       % k1 k-1 k2 k-2 k3 k-3 (s^-1)
fprintf('Directed spanning trees (columns T1 = {A-B, B-C}, T2 = {B-C, C-A}, T3 = {C-A, A-B}):\n');
fprintf('  towards A:  k-2 k-1  +  k2 k3   +  k-1 k3   = D_A\n');
fprintf('  towards B:  k1 k-2   +  k-3 k-2 +  k3 k1    = D_B\n');
fprintf('  towards C:  k1 k2    +  k2 k-3  +  k-1 k-3  = D_C\n');
for s = 1:2
    k = num2cell(sets(s, :)); [k1, km1, k2, km2, k3, km3] = deal(k{:});
    tA = [km2*km1, k2*k3, km1*k3];  tB = [k1*km2, km3*km2, k3*k1];  tC = [k1*k2, k2*km3, km1*km3];
    D = [sum(tA) sum(tB) sum(tC)];  Dt = sum(D);
    W = [-(k1 + km3), km1, k3; k1, -(km1 + k2), km2; km3, k2, -(k3 + km2)];   % dx/dt = W x
    Dmt = round(arrayfun(@(i) det(-W(setdiff(1:3, i), setdiff(1:3, i))), 1:3), 9);   % matrix-tree theorem
    x = [W(1:2, :); 1 1 1] \ [0; 0; 1];                                     % steady state, cT = 1
    Jp = k1*k2*k3/Dt; Jm = km1*km2*km3/Dt;
    fprintf('\nTable column: %s\n', names{s});
    fprintf('  D_A = %g + %g + %g = %g s^-2   (matrix-tree: %g)\n', tA, D(1), Dmt(1));
    fprintf('  D_B = %g + %g + %g = %g s^-2   (matrix-tree: %g)\n', tB, D(2), Dmt(2));
    fprintf('  D_C = %g + %g + %g = %g s^-2   (matrix-tree: %g)\n', tC, D(3), Dmt(3));
    fprintf('  D = %g s^-2; fractions D_X/D = %.3f %.3f %.3f (ODE steady state %.3f %.3f %.3f)\n', Dt, D/Dt, x);
    v1 = k1*x(1) - km1*x(2); if abs(v1) < 1e-12, v1 = 0; end      % round-off at equilibrium
    fprintf('  J+ = %g/%g = %.3f s^-1, J- = %g/%g = %.3f s^-1, J = %.3f s^-1 (k1[A] - k-1[B] = %.3f)\n', ...
            k1*k2*k3, Dt, Jp, km1*km2*km3, Dt, Jm, Jp - Jm, v1);
    fprintf('  algebra check: k1*D_A - k-1*D_B = %g = k1k2k3 - k-1k-2k-3 = %g\n', k1*D(1) - km1*D(2), k1*k2*k3 - km1*km2*km3);
end
% ---- drawing: rows = target state, columns = trees; arrows point towards the target
P = [0 0.6; 0.55 -0.35; -0.55 -0.35];                      % A, B, C
arr = {{[3 2; 2 1], [2 3; 3 1], [2 1; 3 1]}, {[1 2; 3 2], [1 3; 3 2], [3 1; 1 2]}, {[1 2; 2 3], [2 3; 1 3], [2 1; 1 3]}};
lab = {{'k_{-2}k_{-1}', 'k_2k_3', 'k_{-1}k_3'}, {'k_1k_{-2}', 'k_{-3}k_{-2}', 'k_3k_1'}, {'k_1k_2', 'k_2k_{-3}', 'k_{-1}k_{-3}'}};
st = 'ABC';
figure('Visible', 'off', 'Position', [100 100 700 650]);
for i = 1:3
    for j = 1:3
        subplot(3, 3, 3*(i - 1) + j); hold on; axis equal off; axis([-1 1 -0.9 1]);
        e = arr{i}{j};
        for m = 1:2
            a = P(e(m, 1), :); b = P(e(m, 2), :); d = (b - a)/norm(b - a);
            s0 = a + 0.2*d; e0 = b - 0.2*d;
            nv = [-d(2) d(1)]; h = e0 - 0.14*d; notch = e0 - 0.09*d;
            plot([s0(1) notch(1)], [s0(2) notch(2)], 'b', 'LineWidth', 1.2);
            fill([e0(1), h(1) + 0.07*nv(1), notch(1), h(1) - 0.07*nv(1)], [e0(2), h(2) + 0.07*nv(2), notch(2), h(2) - 0.07*nv(2)], 'b', 'EdgeColor', 'b');
        end
        for n = 1:3
            c = 'w'; if n == i, c = [0.92 0.41 0.20]; end
            plot(P(n, 1), P(n, 2), 'o', 'MarkerSize', 16, 'MarkerFaceColor', c, 'MarkerEdgeColor', 'k');
            text(P(n, 1), P(n, 2), st(n), 'HorizontalAlignment', 'center', 'FontWeight', 'bold');
        end
        text(0, -0.8, lab{i}{j}, 'HorizontalAlignment', 'center');
        if j == 1, text(-1.6, 0.1, ['towards ' st(i)], 'FontWeight', 'bold'); end
        if i == 1, title(sprintf('T_%d', j)); end
    end
end
save_figure(gcf, 'fig_king_altman');
