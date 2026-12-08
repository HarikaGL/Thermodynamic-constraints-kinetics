function M = aco2_model()
%ACO2_MODEL  Model functions of the aconitase mechanism (used by aco2_mechanism.m and fig_aco2.m).
%   M = aco2_model() returns constants and function handles:
%     M.kset(mult)              consistent rate constants (struct k.f, k.b); mult = struct('km6', 5, ...) scales
%                               reverse constants AFTER the dependent ones are fixed by Haldane and Wegscheider
%     M.rates(k, y)             net rates v1..v7 at state y = [C A I E EC EAc EAi EI] (mM, mM/s)
%     M.oneway(k, y)            forward and reverse one-way rates
%     M.initial(k, w)           kcat and kcat/Km as assayed at 240 nm (w = 1 C, 2 A, 3 I; ET = 1)
%     M.simulate(k, y0, T, JCS, kIDH, kexp)   state at time T (ode15s, tight tolerances)
%     M.haldane_test(eC, eA, eI)              model-independent Haldane test (main text eq 34)
%   Twin: the functions of the same names in python/aco2_mechanism.py
M.f = [0.909 0.029 0.062]; M.KCA = M.f(2)/M.f(1); M.KAI = M.f(3)/M.f(2);
M.P_FIT = struct('k1', 273, 'km1', 304, 'k2', 77.6, 'k3', 76.4, 'k4', 71.1, 'km4', 82.5, 'k5', 31.0, ...
                 'k6', 135, 'km6', 328, 'k7', 32.2, 'km7', 866);
M.ET = 0.010; M.JCS = 0.005; M.KEXP = 0.002;
M.kset = @(mult) kset(M, mult);
M.rates = @rates; M.oneway = @oneway; M.initial = @initial; M.simulate = @simulate;
M.haldane_test = @(eC, eA, eI) haldane_test(M, eC, eA, eI);
M.y0_sealed = @() [0.5 0 0 M.ET 0 0 0 0]';
end

function k = kset(M, mult)
p = M.P_FIT; KCA = M.KCA; KAI = M.KAI;
K1 = p.k1/p.km1; K6 = p.k6/p.km6; K7 = p.k7/p.km7; K4 = p.k4/p.km4;
km2 = p.k2/(KCA/(K1*K6));                           % Haldane C->A: K1 K2 K6 = K_CA
km3 = p.k3/(K6/K7);                                 % Wegscheider: K3 K7 / K6 = 1
km5 = p.k5/(KAI*K7/K4);                             % Haldane A->I: K4 K5 / K7 = K_AI
k.f = [p.k1 p.k2 p.k3 p.k4 p.k5 p.k6 p.k7];
k.b = [p.km1 km2 km3 p.km4 km5 p.km6 p.km7];
if isfield(mult, 'km6'), k.b(6) = k.b(6)*mult.km6; end
if isfield(mult, 'km7'), k.b(7) = k.b(7)*mult.km7; end
end

function h = haldane_test(M, eC, eA, eI)
h.k_AC = eC/M.KCA; h.k_AI = eI*M.KAI; h.req = h.k_AC + h.k_AI; h.ratio = eA/h.req;
end

function [vf, vr] = oneway(k, y)
C = y(1); A = y(2); I = y(3); E = y(4); EC = y(5); EAc = y(6); EAi = y(7); EI = y(8);
vf = [k.f(1)*E*C, k.f(2)*EC, k.f(3)*EAc, k.f(4)*EAi, k.f(5)*EI, k.f(6)*EAc, k.f(7)*EAi];
vr = [k.b(1)*EC, k.b(2)*EAc, k.b(3)*EAi, k.b(4)*EI, k.b(5)*E*I, k.b(6)*E*A, k.b(7)*E*A];
end

function v = rates(k, y)
[vf, vr] = oneway(k, y); v = vf - vr;
end

function d = rhs(y, k, JCS, kIDH, kexp)
v = rates(k, y);
d = [JCS - kexp*y(1) - v(1); v(6) + v(7); v(5) - kIDH*y(3); -v(1) + v(5) + v(6) + v(7); v(1) - v(2); ...
     v(2) - v(3) - v(6); v(3) - v(4) - v(7); v(4) - v(5)];
end

function y = simulate(k, y0, T, JCS, kIDH, kexp)
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-14);
[~, Y] = ode15s(@(t, y) rhs(y, k, JCS, kIDH, kexp), [0 T], y0(:), opts);
y = Y(end, :)';
end

function [kc, ef] = initial(k, w)
kc = vS(k, w, 1e5); ef = vS(k, w, 1e-7)/1e-7;
end

function r = vS(k, w, S)
m = zeros(1, 3); m(w) = S;                          % [C A I]
a1 = k.f(1)*m(1); b5 = k.b(5)*m(3); b6 = k.b(6)*m(2); b7 = k.b(7)*m(2);
A = [-(a1+b5+b6+b7), k.b(1), k.f(6), k.f(7), k.f(5);
     a1, -(k.b(1)+k.f(2)), k.b(2), 0, 0;
     b6, k.f(2), -(k.b(2)+k.f(3)+k.f(6)), k.b(3), 0;
     b7, 0, k.f(3), -(k.b(3)+k.f(4)+k.f(7)), k.b(4);
     1, 1, 1, 1, 1];
e = A \ [0; 0; 0; 0; 1];
v = rates(k, [m e']');
r = [v(6)+v(7), -(v(6)+v(7)), v(6)+v(7)]; r = r(w);
end
