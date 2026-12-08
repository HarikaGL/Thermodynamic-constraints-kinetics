%LOOP_EXAMPLES  SI Section S2: every elementary loop, and its Wegscheider or Haldane condition, for the networks
%   of the article (find_loops.m, from_reactions.m).  For the random-order enzyme the products around the empty
%   routes are also evaluated with the reported constants of main text Table 4.  Python twin: python/loop_examples.py
[N, s] = from_reactions({'A -> B', 'B -> C', 'C -> A'});
find_loops(N, s, {'r1', 'r2', 'r3'}, 'title', '1. Triangle A <-> B <-> C <-> A (main text, Section 2)');

[N, s] = from_reactions({'A -> B', 'B -> C'});
find_loops(N, s, {'r1', 'r2'}, 'title', '2. Chain A <-> B <-> C (main text, Figure 2a)');

[N, s] = from_reactions({'A -> B', 'B -> C', 'C -> D', 'D -> A', 'A -> C'});
find_loops(N, s, {'r1', 'r2', 'r3', 'r4', 'r5'}, 'title', '3. Square with a diagonal (main text, Figure 2c; SI Section S2(e), Problem 3)');

[N, s] = from_reactions({'E + S -> ES', 'ES -> E + P', 'S -> P'});
find_loops(N, s, {'bind', 'cat', 'overall'}, 'title', ...
    '4. Reversible Michaelis-Menten enzyme and the overall reaction: the loop is the Haldane relation (main text, Section 3)');

bibi = {'E + A -> EA', 'EA + B -> EAB', 'E + B -> EB', 'EB + A -> EAB', 'EAB -> EPQ', ...
        'EPQ -> EP + Q', 'EP -> E + P', 'EPQ -> EQ + P', 'EQ -> E + Q'};
[N, s] = from_reactions(bibi);
names = arrayfun(@(i) sprintf('s%d', i), 1:9, 'UniformOutput', false);
out = find_loops(N, s, names, 'title', '5. Random-order enzyme A + B = P + Q, A-Q absorbed (main text, Section 5.1)', ...
    'cofactors', {'A', 'B', 'P', 'Q'});
kf = [10 10 5 10 100 200 300 100 600]; kb = [100 20 250 10 50 10 10 10 10];
fprintf('Pi+/Pi- around the empty routes with the reported constants of main text Table 4 (1 = consistent):\n');
for i = find(strcmp(out.kind, 'closed loop'))'
    fprintf('  L%-3d %.3f\n', i, prod((kf./kb).^out.loops(i, :)));
end

ck = [bibi, {'EA + P -> EAP', 'EP + A -> EAP', 'EQ + B -> EBQ', 'EB + Q -> EBQ'}];
[N, s] = from_reactions(ck);
names = arrayfun(@(i) sprintf('s%d', i), 1:13, 'UniformOutput', false);
find_loops(N, s, names, 'title', '6. Creatine kinase with two dead-end complexes, A-Q absorbed (SI Section S7.3)', ...
    'cofactors', {'A', 'B', 'P', 'Q'});

aco = {'E + C -> EC', 'EC -> EAc', 'EAc -> EAi', 'EAi -> EI', 'EI -> E + I', 'EAc -> E + A', 'EAi -> E + A'};
[N, s] = from_reactions(aco);
names = arrayfun(@(i) sprintf('R%d', i), 1:7, 'UniformOutput', false);
find_loops(N, s, names, 'title', '7. Aconitase, C, A and I absorbed (main text, Section 5.2, Figure 8)', 'cofactors', {'C', 'A', 'I'});
