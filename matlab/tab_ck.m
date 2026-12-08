%TAB_CK  SI Section S7.3, Tables S13-S15 (and main text Section 5.2, creatine kinase paragraph): the
%   five-step test on the creatine kinase constants of Morrison & James (1965).  Empty routes (boxes)
%   L1-L4, catalytic routes R1-R4 against the measured K_eq, the spread of L3 and L4 over repeated
%   determinations, and the single-constant repairs of L3.  Model in ck_model.m.  Python twin: python/tab_ck.py
M = ck_model(); KD = M.KD; H = M.H; KE = M.KEQ_MEAS;
L = containers.Map(M.LOOPS(:,1), M.LOOPS(:,2)); R = containers.Map(M.ROUTES(:,1), M.ROUTES(:,2));
fprintf('Creatine kinase (Morrison & James 1965), pH 8.0, 30 C\n');
fprintf('  states %d, steps %d, independent loops %d; K5 = V1/V2 = %.3f\n', numel(M.STATES), numel(M.KIND), ...
        numel(M.KIND) - numel(M.STATES) + 1, M.V1/M.V2);
fprintf('Table S14, empty routes (product must be 1):\n');
for i = 1:4, fprintf('  %s %s: product = %.3f\n', M.LOOPS{i,1}, mat2str(M.LOOPS{i,2}), ck_prod(M.LOOPS{i,2}, KD, M)); end
l3 = [];
for a = [0.17 0.14], for p = [15.6 19.0], for ip = [8.0 16.5]
    kd = KD; kd.Kia = a; kd.Kip = p; kd.KIp = ip; l3(end+1) = ck_prod(L('L3'), kd, M); %#ok<AGROW>
end, end, end
fprintf('  L3 over repeated determinations (Kia 0.14-0.17, Kip 15.6-19, KIp 8-16.5): %.2f-%.2f\n', min(l3), max(l3));
l4 = [];
for q = [1.2 0.71 1.34], for b = [8.6 6.7 4.1], for Ib = [20.6 14.0], for Iq = [2.79 3.5]
    kd = KD; kd.Kiq = q; kd.Kib = b; kd.KIb = Ib; kd.KIq = Iq; l4(end+1) = ck_prod(L('L4'), kd, M); %#ok<AGROW>
end, end, end, end
fprintf('  L4 over repeated determinations (Kiq 0.71-1.34, Kib 4.1-8.6, KIb 14-20.6, KIq 2.79-3.5): %.2f-%.2f\n', min(l4), max(l4));
t5 = KD; t5.Kiq = 1.34; t8 = KD; t8.Kib = 4.1; t8.KIb = 14.0; t8.KIq = 3.5;
fprintf('  L4 with one experiment each: Morrison-James Table 5 set %.2f, Morrison-James Table 8 set %.2f\n', ck_prod(L('L4'), t5, M), ck_prod(L('L4'), t8, M));
fprintf('Table S14, catalytic routes (product x [H+] must be K_eq = %.1e M):\n', KE);
for i = 1:4
    k = ck_prod(M.ROUTES{i,2}, KD, M)*H;
    fprintf('  %s %s: K_eq = %.3g M, ratio to measured = %.2f\n', M.ROUTES{i,1}, mat2str(M.ROUTES{i,2}), k, k/KE);
end
rel = sqrt((M.sV1/M.V1)^2 + (M.sV2/M.V2)^2 + (M.SE.Kia/KD.Kia)^2 + (M.SE.Kb/KD.Kb)^2 + (M.SE.Kip/KD.Kip)^2 + (M.SE.Kq/KD.Kq)^2);
fprintf('  R1 uncertainty: +/- %.2g M\n', ck_prod(R('R1'), KD, M)*H*rel);
L3 = ck_prod(L('L3'), KD, M); f = 1/L3;
fprintf('Table S15, single-constant repairs of L3 = %.3f (factor %.3f):\n', L3, f);
names = {'KIa', 'KIp', 'Kip', 'Kia'}; mult = [1/f f 1/f f];
for i = 1:4
    kd = KD; s = names{i}; kd.(s) = KD.(s)*mult(i);
    r = arrayfun(@(j) ck_prod(M.ROUTES{j,2}, kd, M)*H/KE, 1:4);
    fprintf('  %s: %g -> %.3g (%+.1f SE); L1 = %.2f, L2 = %.2f, L3 = %.2f; routes/K_eq = %.2f, %.2f, %.2f, %.2f\n', s, KD.(s), ...
            kd.(s), (kd.(s) - KD.(s))/M.SE.(s), ck_prod(L('L1'), kd, M), ck_prod(L('L2'), kd, M), ck_prod(L('L3'), kd, M), r);
end
