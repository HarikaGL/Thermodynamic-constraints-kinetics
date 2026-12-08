%TAB_LOOPS_RANK  SI Section S2, Tables S1 and S2: loops of the square with a diagonal, and the rank of the
%   stoichiometric matrix, the number of independent loops (n_reactions - rank) and of conservation
%   relations (n_species - rank) for the example networks.  A basis of loops is read from rref(N).
%   Every elementary loop and its Wegscheider condition: loop_examples.m.  Python twin: python/tab_loops_rank.py
% aconitase (main text Figure 7): rows C, A, I, E, E.C, E.Ac, E.Ai, E.I; columns R1-R7
A = [-1 0 0 0 0 0 0; 0 0 0 0 0 1 1; 0 0 0 0 1 0 0; -1 0 0 0 1 1 1; 1 -1 0 0 0 0 0; 0 1 -1 0 0 -1 0; 0 0 1 -1 0 0 -1; 0 0 0 1 -1 0 0];
nets = {'chain A <-> B <-> C',          [-1 0; 1 -1; 0 1];
        'triangle',                     [-1 0 1; 1 -1 0; 0 1 -1];
        'square with a diagonal',       [-1 0 0 1 -1; 1 -1 0 0 0; 0 1 -1 0 1; 0 0 1 -1 0];
        'aconitase, enzyme forms only', A(4:8, :);
        'aconitase, all species',       A};
fprintf('Table S2: rank and independent loops\n');
for i = 1:size(nets, 1)
    N = nets{i, 2}; r = rank(N); n = size(N, 2);
    [Rr, p] = rref(N); fr = setdiff(1:n, p); Z = zeros(n, numel(fr));
    for k = 1:numel(fr), Z(fr(k), k) = 1; Z(p, k) = -Rr(1:numel(p), fr(k)); end
    fprintf('  %-30s %d x %d  rank %d  loops %d  conservation relations %d', nets{i, 1}, size(N, 1), n, r, n - r, size(N, 1) - r);
    if ~isempty(Z), fprintf('   loop basis: %s', mat2str(Z')); end
    fprintf('\n');
end
S = nets{3, 2};
L = [1 1 0 0 -1; 0 0 1 1 1; 1 1 1 1 0];
fprintf('\nTable S1: loops of the square with a diagonal (columns r1..r5)\n');
for i = 1:3, fprintf('  %s   N*nu = %s\n', mat2str(L(i, :)), mat2str((S*L(i, :)')')); end
fprintf('  outer loop = loop 1 + loop 2: %d\n', isequal(L(3, :), L(1, :) + L(2, :)));
