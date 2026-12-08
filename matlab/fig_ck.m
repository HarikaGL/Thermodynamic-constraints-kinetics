function fig_ck
%FIG_CK  SI Section S7.3, Figure S4: creatine kinase (Morrison & James 1965).  (a) Nine enzyme states and thirteen
%   reversible steps, each drawn as a pair of arrows (forward as in SI Table S13, blue; reverse, orange); dead-end
%   complexes dashed; empty routes L1-L4 labelled with their products.  (b) L1-L4 as closed cycles, read once
%   around: bold arrow = direction used (blue forward, orange reverse), faint arrow = other direction; each edge
%   carries its factor in Morrison and James's dissociation constants.  Model in ck_model.m.
%   Writes output/matlab/figures/fig_ck.pdf.  Python twin: python/fig_ck.py (its PDF is the one printed in the SI)
P = struct('EAB',[0 0],'EA',[2.6 1.7],'EB',[2.6 -1.7],'E',[5.2 0],'EP',[7.8 1.7],'EQ',[7.8 -1.7],'EPQ',[10.4 0], ...
           'EAP',[5.2 3.3],'EBQ',[5.2 -3.3]);
LAB = struct('E','E','EA','E.A','EB','E.B','EAB','E.A.B','EPQ','E.P.Q','EP','E.P','EQ','E.Q','EAP','E.A.P','EBQ','E.B.Q');
fwd = [42 120 214]/255; rev = [235 104 52]/255; ink = [0.13 0.13 0.13]; gray = [0.54 0.54 0.52];
ST = {'E','EA'; 'EA','EAB'; 'E','EB'; 'EB','EAB'; 'EAB','EPQ'; 'EPQ','EP'; 'EP','E'; 'EPQ','EQ'; 'EQ','E'; ...
      'EA','EAP'; 'EP','EAP'; 'EB','EBQ'; 'EQ','EBQ'};
M = ck_model(); sym = M.SYM; bind = M.KIND == 1; kd = M.KD;
tex = {'K_{ia}','K_b','K_{ib}','K_a','','K_q','K_{ip}','K_p','K_{iq}','K_{Ip}','K_{Ia}','K_{Iq}','K_{Ib}'};
loops = M.LOOPS(:, 2)';
G = cellfun(@(p) ck_prod(p, kd, M), loops);
names = fieldnames(P); w = struct(); h = 0.44; off = 0.14;
for i = 1:numel(names), w.(names{i}) = 0.55 + 0.17*numel(LAB.(names{i})); end
figure('Visible', 'off', 'Position', [100 100 700 940]);
axes('Position', [0 0.47 1 0.53]); hold on; axis equal off; xlim([-1.0 11.4]); ylim([-5.5 3.9]);
text(-0.95, 3.7, 'a', 'FontWeight', 'bold', 'FontSize', 11);
for n = [1:4 6:13]
  a = ST{n,1}; b = ST{n,2}; pa = P.(a); pb = P.(b); d = pb - pa;
  ta = min((w.(a)/2 + 0.08)/max(abs(d(1)), eps), (h/2 + 0.1)/max(abs(d(2)), eps));
  tb = min((w.(b)/2 + 0.08)/max(abs(d(1)), eps), (h/2 + 0.1)/max(abs(d(2)), eps));
  s = pa + ta*d; e = pb - tb*d; u = (e - s)/norm(e - s); nrm = [-u(2) u(1)];
  arrow([s + off*nrm; e + off*nrm], fwd, 1.4);
  arrow([e - off*nrm; s - off*nrm], rev, 1.4);
  m = (s + e)/2 + 0.40*nrm;
  text(m(1), m(2), num2str(n), 'Color', ink, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'FontSize', 9);
end
y0 = -h/2 - 0.04;
arrow([P.EAB(1) - 0.3, y0; P.EAB(1) - 0.3, -4.5; P.EPQ(1) + 0.3, -4.5; P.EPQ(1) + 0.3, y0], fwd, 1.4);
arrow([P.EPQ(1) - 0.3, y0; P.EPQ(1) - 0.3, -4.15; P.EAB(1) + 0.3, -4.15; P.EAB(1) + 0.3, y0], rev, 1.4);
text(5.2, -4.85, '5  catalysis (E.A.B <=> E.P.Q)', 'HorizontalAlignment', 'center', 'FontWeight', 'bold', 'FontSize', 9);
for i = 1:numel(names)
  p = P.(names{i}); ww = w.(names{i}); fc = [0.96 0.96 0.95]; ls = '-';
  if any(strcmp(names{i}, {'EAP','EBQ'})), fc = [0.93 0.91 0.95]; ls = '--'; end
  rectangle('Position', [p(1) - ww/2, p(2) - h/2, ww, h], 'Curvature', 0.4, 'FaceColor', fc, 'EdgeColor', ink, 'LineStyle', ls);
  text(p(1), p(2), LAB.(names{i}), 'HorizontalAlignment', 'center', 'FontSize', 8);
end
lp = [2.6 0; 7.8 0; 5.2 1.55; 5.2 -1.55];
for i = 1:4
  text(lp(i,1), lp(i,2) + 0.22, sprintf('L%d', i), 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
  text(lp(i,1), lp(i,2) - 0.22, sprintf('%.2f', G(i)), 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
end
text(10.9, 3.15, 'dead-end complexes (dashed)', 'FontSize', 7, 'Color', gray, 'HorizontalAlignment', 'right');
arrow([-0.9 -5.3; -0.4 -5.3], fwd, 1.4); text(-0.3, -5.3, 'forward direction (Table S13)', 'FontSize', 7);
arrow([3.0 -5.3; 2.5 -5.3], rev, 1.4); text(3.1, -5.3, 'reverse direction', 'FontSize', 7);
text(11.35, -5.3, 'A = MgADP^-, B = PCr, P = creatine, Q = MgATP^{2-}', 'FontSize', 7, 'Color', gray, 'HorizontalAlignment', 'right');
% ---------- panel b ----------
axes('Position', [0 0 1 0.45]); hold on; axis equal off; xlim([0 12]); ylim([-6.9 4.6]);
text(0.05, 4.4, 'b', 'FontWeight', 'bold', 'FontSize', 11);
title_ = {'substrate box', 'product box', 'E.A.P box', 'E.B.Q box'};
crn = [-2.0 1.75; 2.0 1.75; 2.0 -1.75; -2.0 -1.75]; C = [2.9 2.1; 8.9 2.1; 2.9 -3.55; 8.9 -3.55];
for i = 1:4
  pth = loops{i}; pts = crn + C(i,:); st = cell(1, 4);
  for j = 1:4
    n = abs(pth(j)); if pth(j) > 0, st{j} = ST{n,1}; else, st{j} = ST{n,2}; end
  end
  for j = 1:4
    p0 = pts(j,:); p1 = pts(mod(j, 4) + 1,:); d = (p1 - p0)/norm(p1 - p0); nrm = [-d(2) d(1)];
    g = 0.34; if abs(d(1)) > 0.5, g = 0.66; end
    n = abs(pth(j));
    if pth(j) > 0, used = fwd; unused = rev; sg = '+'; else, used = rev; unused = fwd; sg = '-'; end
    arrow([p0 + g*d + 0.12*nrm; p1 - g*d + 0.12*nrm], used, 1.7);
    arrow([p1 - g*d - 0.12*nrm; p0 + g*d - 0.12*nrm], 0.35*unused + 0.65, 0.8);
    if bind(n) == (pth(j) > 0), lab = sprintf('%s%d: 1/%s = 1/%g', sg, n, tex{n}, kd.(sym{n}));
    else, lab = sprintf('%s%d: %s = %g', sg, n, tex{n}, kd.(sym{n})); end
    rot = 0; o = 0.3; if abs(d(1)) < 0.5, rot = 90; o = 0.38; end
    mm = (p0 + p1)/2 + o*nrm;
    text(mm(1), mm(2), lab, 'Color', used, 'FontSize', 7, 'HorizontalAlignment', 'center', 'Rotation', rot);
  end
  for j = 1:4
    lb = LAB.(st{j}); ww = 0.25 + 0.11*numel(lb); fc = [0.96 0.96 0.95];
    if any(strcmp(st{j}, {'EAP','EBQ'})), fc = [0.93 0.91 0.95]; end
    rectangle('Position', [pts(j,1) - ww/2, pts(j,2) - 0.15, ww, 0.3], 'Curvature', 0.3, 'FaceColor', fc, 'EdgeColor', ink);
    text(pts(j,1), pts(j,2), lb, 'HorizontalAlignment', 'center', 'FontSize', 7);
  end
  text(C(i,1), C(i,2) + 0.3, sprintf('L%d', i), 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
  text(C(i,1), C(i,2) - 0.05, title_{i}, 'FontSize', 7, 'HorizontalAlignment', 'center');
  text(C(i,1), C(i,2) - 0.4, sprintf('product = %.2f', G(i)), 'FontSize', 7.3, 'HorizontalAlignment', 'center');
end
text(0.1, -6.6, ['Bold arrow: direction in which the cycle is read (blue forward, orange reverse); faint arrow: the other ', ...
     'direction. Binding step: factor 1/K forward, K in reverse; release step the opposite (K in mM).'], 'FontSize', 7, 'Color', gray);
fprintf('fig_ck: L1 = %.3f, L2 = %.3f, L3 = %.3f, L4 = %.3f\n', G);
save_figure(gcf, 'fig_ck');
end

function arrow(xy, col, lw)
d = xy(end,:) - xy(end-1,:); u = d/norm(d); n = [-u(2) u(1)]; e = xy(end,:);
L = 0.22; Wd = 0.08; xy(end,:) = e - 0.65*L*u;
plot(xy(:,1), xy(:,2), 'Color', col, 'LineWidth', lw);
tip = [e; e - L*u + Wd*n; e - 0.65*L*u; e - L*u - Wd*n]; fill(tip(:,1), tip(:,2), col, 'EdgeColor', 'none');
end
