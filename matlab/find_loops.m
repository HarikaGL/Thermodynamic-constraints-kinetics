function out = find_loops(N, species, reactions, varargin)
%FIND_LOOPS  List every loop of a reaction network from its stoichiometric matrix.
%
%   Supporting Information for "Detailed Balance, Wegscheider Loops and Haldane Relations:
%   How Thermodynamics Constrains Rate Constants" (J. Chem. Educ.), Section S2.
%
%   out = find_loops(N, species, reactions)
%   out = find_loops(N, species, reactions, 'title', T, 'cofactors', C, 'fixed', F)
%
%   N          stoichiometric matrix, rows = species, columns = reactions
%              (negative = consumed, positive = formed; build it with from_reactions.m)
%   species    cell array of species names (one per row)
%   reactions  cell array of reaction names (one per column)
%   'cofactors' species absorbed into apparent constants (ATP, ADP, Pi, H2O, ...).
%              A loop that exchanges them is a driven loop: prod K'^nu equals the
%              apparent equilibrium constant of its net cofactor reaction (Gamma).
%   'fixed'    pools held at constant concentration.  A null vector that converts one
%              fixed pool into another is a pathway, not a loop.
%
%   A loop is a vector nu of reaction multiples with N*nu = 0.  The function
%     1. computes rank(N) and the number of independent loops, n_reactions - rank(N);
%     2. lists ALL elementary loops (null vectors of minimal support): a set S of
%        reactions carries one exactly when rank(N(:,S)) = |S|-1 and the null vector of
%        N(:,S) has no zero entry; all subsets of up to rank+1 reactions are tested;
%     3. chooses an independent set (shortest loops first) and writes every other loop
%        as a combination of it;
%     4. prints the Wegscheider condition prod_j K_j^nu_j = 1 of each closed loop.
%   The search is exhaustive and meant for textbook-size networks (about 20 reactions).
%   Requires MATLAB R2020a or later.  Examples: loop_examples.m.  Python twin: python/find_loops.py

if nargin < 2 || isempty(species)
    species = arrayfun(@(i) sprintf('S%d', i), 1:size(N, 1), 'UniformOutput', false);
end
if nargin < 3 || isempty(reactions)
    reactions = arrayfun(@(j) sprintf('r%d', j), 1:size(N, 2), 'UniformOutput', false);
end
p = struct('title', '', 'cofactors', {{}}, 'fixed', {{}}, 'quiet', false);
for k = 1:2:numel(varargin), p.(varargin{k}) = varargin{k+1}; end
[m, n] = size(N);
cof = p.cofactors(ismember(p.cofactors, species));
fix = p.fixed(ismember(p.fixed, species));
ext = [cof(:); fix(:)]';
introws = find(~ismember(species, ext));
Ni = N(introws, :);
if isempty(Ni), Ni = zeros(1, n); end
r = rank(Ni);
nind = n - r;

% ---- 2. all elementary loops
loops = zeros(0, n);
for k = 1:min(r + 1, n)
    S = nchoosek(1:n, k);
    for s = 1:size(S, 1)
        sub = Ni(:, S(s, :));
        if rank(sub) ~= k - 1, continue; end
        v = null_rational(sub);
        if any(v == 0), continue; end          % a smaller loop hides inside this set
        w = zeros(1, n); w(S(s, :)) = v;
        loops(end + 1, :) = w;                 %#ok<AGROW>
    end
end
nl = size(loops, 1);

% ---- classify: closed loop, driven loop or pathway
kind = cell(nl, 1); net = zeros(nl, numel(ext));
for i = 1:nl
    for e = 1:numel(ext)
        net(i, e) = N(strcmp(species, ext{e}), :) * loops(i, :)';
    end
    if any(net(i, numel(cof) + 1:end) ~= 0), kind{i} = 'pathway';
    elseif any(net(i, 1:numel(cof)) ~= 0), kind{i} = 'driven loop';
    else, kind{i} = 'closed loop'; end
end

% ---- 3. independent set (shortest first) and decomposition of the rest
[~, order] = sortrows([sum(loops ~= 0, 2), (1:nl)']);
basis = [];
for i = order'
    if numel(basis) == nind, break; end
    if rank(loops([basis, i], :)) == numel(basis) + 1, basis(end + 1) = i; end %#ok<AGROW>
end
coef = zeros(nl, numel(basis));
if ~isempty(basis)
    coef = round((loops(basis, :)' \ loops')' * 1e6) / 1e6;
end

% ---- output
if ~p.quiet
    fprintf('%s\n', repmat('=', 1, 78));
    if ~isempty(p.title), fprintf('%s\n', p.title); end
    fprintf('species (%d): %s\n', m, strjoin(species, ', '));
    if ~isempty(cof), fprintf('cofactors absorbed into apparent constants: %s\n', strjoin(cof, ', ')); end
    if ~isempty(fix), fprintf('pools held fixed: %s\n', strjoin(fix, ', ')); end
    fprintf('reactions (%d): %s\n', n, strjoin(reactions, ', '));
    if isempty(ext), used = 'N'; else, used = 'rows used'; end
    fprintf('rank(%s) = %d  ->  independent null vectors = %d - %d = %d\n', used, r, n, r, nind);
    nloop = sum(~strcmp(kind, 'pathway'));
    fprintf('elementary null vectors found: %d  (%d loop(s), %d pathway(s))\n', nl, nloop, nl - nloop);
    if nl == 0, fprintf('  none: the network has no loop, so there is no Wegscheider condition\n'); end
    for i = 1:nl
        if ismember(i, basis), st = 'independent'; else, st = 'dependent'; end
        fprintf('  L%-3d nu = [%s]   [%s, %s]\n', i, strjoin(arrayfun(@num2str, loops(i, :), ...
                'UniformOutput', false), ', '), kind{i}, st);
        fprintf('        route: %s\n', route_str(loops(i, :), reactions));
        [lhs, rhs] = product_str(loops(i, :), reactions, ~isempty(ext));
        switch kind{i}
            case 'closed loop'
                fprintf('        Wegscheider: %s = %s\n', lhs, rhs);
            case 'driven loop'
                fprintf('        net exchange: %s\n', net_str(net(i, :), ext));
                if strcmp(rhs, '1'), ratio = lhs; else, ratio = sprintf('(%s)/(%s)', lhs, rhs); end
                fprintf('        condition: %s = K''(net exchange) (Haldane relation of a catalytic route; Gamma of an ATP-driven loop)\n', ratio);
            otherwise
                fprintf('        net exchange: %s\n', net_str(net(i, :), ext));
                fprintf('        converts one fixed pool into another: a pathway, no Wegscheider condition\n');
        end
    end
    for i = setdiff(1:nl, basis)
        terms = {};
        for b = 1:numel(basis)
            if coef(i, b) ~= 0, terms{end + 1} = sprintf('%g*L%d', coef(i, b), basis(b)); end %#ok<AGROW>
        end
        fprintf('  L%d = %s   (dependent)\n', i, strrep(strjoin(terms, ' + '), '+ -', '- '));
    end
end
out = struct('rank', r, 'n_independent', nind, 'loops', loops, 'kind', {kind}, ...
             'independent', basis, 'coefficients', coef);
end

% ----------------------------------------------------------------------- helpers
function v = null_rational(A)
% single null vector of A (nullity 1) as coprime integers, first nonzero entry positive
[R, piv] = rref(A);
k = size(A, 2); free = setdiff(1:k, piv);
v = zeros(1, k); v(free(1)) = 1; v(piv) = -R(1:numel(piv), free(1))';
[~, den] = rat(v); L = 1; for d = den, L = lcm(L, d); end
v = round(v * L);
g = 0; for x = v(v ~= 0), g = gcd(g, abs(x)); end
v = v / g;
first = v(find(v ~= 0, 1));
if first < 0, v = -v; end
end

function s = route_str(v, names)
s = '';
for j = find(v)
    mag = ''; if abs(v(j)) ~= 1, mag = sprintf('%d*', abs(v(j))); end
    if isempty(s), if v(j) < 0, s = ['-' mag names{j}]; else, s = [mag names{j}]; end
    elseif v(j) < 0, s = [s ' - ' mag names{j}];
    else, s = [s ' + ' mag names{j}]; end
end
end

function [lhs, rhs] = product_str(v, names, primed)
if primed, K = 'K'''; else, K = 'K'; end
L = {}; R = {};
for j = find(v)
    t = [K '_' names{j}]; if abs(v(j)) ~= 1, t = sprintf('%s^%d', t, abs(v(j))); end
    if v(j) > 0, L{end + 1} = t; else, R{end + 1} = t; end %#ok<AGROW>
end
lhs = strjoin(L, ' '); rhs = strjoin(R, ' ');
if isempty(lhs), lhs = '1'; end
if isempty(rhs), rhs = '1'; end
end

function s = net_str(change, names)
L = {}; R = {};
for e = find(change)
    c = abs(change(e)); t = names{e}; if c ~= 1, t = sprintf('%d %s', c, t); end
    if change(e) < 0, L{end + 1} = t; else, R{end + 1} = t; end %#ok<AGROW>
end
if isempty(L), L = {'nothing'}; end
if isempty(R), R = {'nothing'}; end
s = [strjoin(L, ' + ') ' -> ' strjoin(R, ' + ')];
end
