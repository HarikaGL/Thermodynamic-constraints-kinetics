function M = ck_model()
%CK_MODEL  Creatine kinase (Morrison & James, Biochem. J. 1965, 97, 37-52; pH 8.0, 30 degC, free Mg2+ 1 mM).
%   M = ck_model() returns the constants and the step, loop and route tables used by tab_ck.m and fig_ck.m
%   (SI Section S7.3).  A = MgADP-, B = phosphocreatine, P = creatine, Q = MgATP2-; dissociation constants
%   in mM.  Forward direction of each step: binding (1-4, 10-13), conversion E.A.B -> E.P.Q (5), release
%   (6-9).  Twin: python/ck_model.py.  Use ck_prod(path, M.KD, M) for the product along a signed path.
M.STATES = {'E', 'EA', 'EB', 'EAB', 'EPQ', 'EP', 'EQ', 'EAP', 'EBQ'};
M.KD = struct('Kia', 0.17, 'Kb', 2.9, 'Kib', 8.6, 'Ka', 0.05, 'Kq', 0.48, 'Kip', 15.6, 'Kp', 6.1, 'Kiq', 1.2, ...
              'KIp', 8.0, 'KIa', 0.12, 'KIq', 2.79, 'KIb', 20.6);
M.SE = struct('Kia', 0.02, 'Kb', 0.3, 'Kib', 1.3, 'Ka', 0.01, 'Kq', 0.10, 'Kip', 4.9, 'Kp', 1.0, 'Kiq', 0.3, ...
              'KIa', 0.12*0.34/0.63, 'KIp', std([7.3 9.8 6.4])/sqrt(3));
M.V1 = 0.204; M.V2 = 0.111; M.sV1 = 0.005; M.sV2 = 0.006;
M.H = 1e-8; M.KEQ_MEAS = 3.0e-10;
% steps 1..13: from, to, kind (1 bind, 0 conversion, -1 release), symbol
M.FROM = {'E','EA','E','EB','EAB','EPQ','EP','EPQ','EQ','EA','EP','EB','EQ'};
M.TO   = {'EA','EAB','EB','EAB','EPQ','EP','E','EQ','E','EAP','EAP','EBQ','EBQ'};
M.KIND = [1 1 1 1 0 -1 -1 -1 -1 1 1 1 1];
M.SYM  = {'Kia','Kb','Kib','Ka','','Kq','Kip','Kp','Kiq','KIp','KIa','KIq','KIb'};
M.LOOPS = {'L1', [3 4 -2 -1]; 'L2', [6 7 -9 -8]; 'L3', [-7 11 -10 -1]; 'L4', [3 12 -13 9]};
M.ROUTES = {'R1', [-7 -6 -5 -2 -1]; 'R2', [-9 -8 -5 -2 -1]; 'R3', [-7 -6 -5 -4 -3]; 'R4', [-9 -8 -5 -4 -3]};
end
