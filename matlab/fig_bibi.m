function fig_bibi
%FIG_BIBI  Main text Figure 6 (Section 5.1). (a) The random-order mechanism A + B <=> P + Q as a graph of seven
%   enzyme states; every reversible step is drawn as a pair of arrows, forward direction (as in main text Table 4)
%   in blue and reverse direction in orange. (b) The two empty routes drawn as closed cycles, read once around: on
%   each edge the arrow used by the cycle is bold (blue = step run forward, factor K; orange = run in reverse,
%   factor 1/K) and the other direction is faint.  Writes output/matlab/figures/fig_bibi.pdf.
%   Python twin: python/fig_bibi.py (its PDF is the one printed in the article)
P = struct('EAB', [0 0], 'EA', [2.6 1.7], 'EB', [2.6 -1.7], 'E', [5.2 0], 'EP', [7.8 1.7], 'EQ', [7.8 -1.7], 'EPQ', [10.4 0]);
LAB = struct('E', 'E', 'EA', 'E.A', 'EB', 'E.B', 'EAB', 'E.A.B', 'EPQ', 'E.P.Q', 'EP', 'E.P', 'EQ', 'E.Q');
fwd = [42 120 214]/255; rev = [235 104 52]/255; ink = [0.07 0.07 0.07];
state_fill = [230 239 250]/255; state_edge = [31 78 121]/255;
S = {1,'E','EA'; 2,'EA','EAB'; 3,'E','EB'; 4,'EB','EAB'; 6,'EPQ','EP'; 7,'EP','E'; 8,'EPQ','EQ'; 9,'EQ','E'};
kf = [10 10 5 10 100 200 300 100 600]; kb = [100 20 250 10 50 10 10 10 10]; K = kf./kb;
G = [K(1)*K(2)/(K(4)*K(3)), K(6)*K(7)/(K(9)*K(8))];
names = fieldnames(P); w = struct(); h = 0.48; off = 0.145;
for i = 1:numel(names), w.(names{i}) = 0.62 + 0.19*numel(LAB.(names{i})); end
figure('Visible', 'off', 'Position', [100 100 720 635]);
axes('Position', [0 0.405 1 0.59]); hold on; axis equal off; xlim([-1.05 11.45]); ylim([-4.05 2.55]);
text(-0.98, 2.35, '(a)', 'Color', ink, 'FontWeight', 'bold', 'FontSize', 11);
for i = 1:size(S, 1)
  a = S{i,2}; b = S{i,3}; pa = P.(a); pb = P.(b); d = pb - pa;
  ta = min((w.(a)/2 + 0.08)/max(abs(d(1)), eps), (h/2 + 0.1)/max(abs(d(2)), eps));
  tb = min((w.(b)/2 + 0.08)/max(abs(d(1)), eps), (h/2 + 0.1)/max(abs(d(2)), eps));
  s = pa + ta*d; e = pb - tb*d; u = (e - s)/norm(e - s); nrm = [-u(2) u(1)];
  arrow([s + off*nrm; e + off*nrm], fwd, 1.4);        % forward, as defined in main text Table 4
  arrow([e - off*nrm; s - off*nrm], rev, 1.4);        % reverse
  m = (s + e)/2 + 0.42*nrm;
  text(m(1), m(2), num2str(S{i,1}), 'Color', ink, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'FontSize', 9.5);
end
y0 = -h/2 - 0.04;                                      % step 5: forward (outer) and reverse (inner) routes below
arrow([P.EAB(1) - 0.3, y0; P.EAB(1) - 0.3, -2.85; P.EPQ(1) + 0.3, -2.75; P.EPQ(1) + 0.3, y0], fwd, 1.4);
arrow([P.EPQ(1) - 0.3, y0; P.EPQ(1) - 0.3, -2.35; P.EAB(1) + 0.3, -2.4; P.EAB(1) + 0.3, y0], rev, 1.4);
text(5.2, -3.26, '5  catalysis (A + B <=> P + Q on the enzyme)', 'Color', ink, 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 9.5);
for i = 1:numel(names)
  p = P.(names{i}); ww = w.(names{i});
  rectangle('Position', [p(1) - ww/2, p(2) - h/2, ww, h], 'Curvature', 0.4, 'FaceColor', state_fill, 'EdgeColor', state_edge, 'LineWidth', 1.0);
  text(p(1), p(2), LAB.(names{i}), 'Color', ink, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'FontSize', 9.5);
end
text(2.6, 0.22, 'L1', 'Color', ink, 'FontWeight', 'bold', 'FontSize', 10, 'HorizontalAlignment', 'center');
text(2.6, -0.22, sprintf('%.2f', G(1)), 'Color', ink, 'FontWeight', 'bold', 'FontSize', 10, 'HorizontalAlignment', 'center');
text(7.8, 0.22, 'L2', 'Color', ink, 'FontWeight', 'bold', 'FontSize', 10, 'HorizontalAlignment', 'center');
text(7.8, -0.22, sprintf('%.2f', G(2)), 'Color', ink, 'FontWeight', 'bold', 'FontSize', 10, 'HorizontalAlignment', 'center');
arrow([-0.9 -3.82; -0.4 -3.82], fwd, 1.4); text(-0.3, -3.82, 'forward direction (Table 4)', 'Color', ink, 'FontSize', 8.5);
arrow([3.3 -3.82; 2.8 -3.82], rev, 1.4); text(3.4, -3.82, 'reverse direction', 'Color', ink, 'FontSize', 8.5);
text(11.38, -3.82, 'L1: steps 1, 2, -4, -3;   L2: 6, 7, -9, -8', 'FontSize', 8.5, 'Color', ink, 'HorizontalAlignment', 'right');
% ---------- panel b ----------
axes('Position', [0 0.01 1 0.385]); hold on; axis equal off; xlim([0 12]); ylim([-0.78 3.72]);
text(0.05, 3.48, '(b)', 'Color', ink, 'FontWeight', 'bold', 'FontSize', 11);
CYC = {'L1', {'E','EA','EAB','EB'}, [1 2 -4 -3]; 'L2', {'EPQ','EP','E','EQ'}, [6 7 -9 -8]};
crn = [-1.65 1.15; 1.65 1.15; 1.65 -1.15; -1.65 -1.15];   % read clockwise
for i = 1:2
  c = [3 + 6*(i - 1), 1.78]; pts = crn + c; sg = CYC{i,3}; pr = 1;
  for j = 1:4
    p0 = pts(j,:); p1 = pts(mod(j, 4) + 1,:); d = (p1 - p0)/norm(p1 - p0); nrm = [-d(2) d(1)];   % outward
    g = 0.38; if abs(d(1)) > 0.5, g = 0.68; end
    k = abs(sg(j));
    if sg(j) > 0, used = fwd; unused = rev; f = K(k); lab = sprintf('+%d: K_{%d} = %.3g', k, k, K(k));
    else, used = rev; unused = fwd; f = 1/K(k); lab = sprintf('-%d: 1/K_{%d} = 1/%.3g', k, k, K(k)); end
    arrow([p0 + g*d + 0.12*nrm; p1 - g*d + 0.12*nrm], used, 1.7);                     % direction read
    arrow([p1 - g*d - 0.12*nrm; p0 + g*d - 0.12*nrm], 0.35*unused + 0.65, 0.8);       % faint: other direction
    pr = pr*f; rot = 0; o = 0.34; if abs(d(1)) < 0.5, rot = 90; o = 0.30; end
    mm = (p0 + p1)/2 + o*nrm;
    text(mm(1), mm(2), lab, 'Color', used, 'FontSize', 8.5, 'HorizontalAlignment', 'center', 'Rotation', rot);
  end
  for j = 1:4
    lb = LAB.(CYC{i,2}{j}); ww = 0.30 + 0.13*numel(lb);
    rectangle('Position', [pts(j,1) - ww/2, pts(j,2) - 0.18, ww, 0.36], 'Curvature', 0.3, 'FaceColor', state_fill, 'EdgeColor', state_edge, 'LineWidth', 0.9);
    text(pts(j,1), pts(j,2), lb, 'Color', ink, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'FontSize', 8.5);
  end
  text(c(1), c(2) + 0.18, CYC{i,1}, 'Color', ink, 'FontWeight', 'bold', 'FontSize', 10, 'HorizontalAlignment', 'center');
  text(c(1), c(2) - 0.24, sprintf('product = %.3f', pr), 'Color', ink, 'FontSize', 9, 'HorizontalAlignment', 'center');
end
text(0.1, -0.25, ['Bold arrow: direction in which the cycle is read (blue, step run forward, factor K; orange, run in reverse, ', ...
     'factor 1/K). Faint arrow: the other direction of the same reversible step.'], 'FontSize', 8.5, 'Color', ink);
fprintf('fig_bibi: L1 = %.3f, L2 = %.3f\n', G);
save_figure(gcf, 'fig_bibi');
end

function arrow(xy, col, lw)
%ARROW  Polyline through the rows of xy with a filled arrowhead at the last point.
d = xy(end,:) - xy(end-1,:); u = d/norm(d); n = [-u(2) u(1)]; e = xy(end,:);
L = 0.22; Wd = 0.08;
xy(end,:) = e - 0.65*L*u;
plot(xy(:,1), xy(:,2), 'Color', col, 'LineWidth', lw);
tip = [e; e - L*u + Wd*n; e - 0.65*L*u; e - L*u - Wd*n]; fill(tip(:,1), tip(:,2), col, 'EdgeColor', 'none');
end
