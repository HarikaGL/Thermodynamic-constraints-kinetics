function [N, species] = from_reactions(rxns, species)
%FROM_REACTIONS  Stoichiometric matrix from reaction strings such as '2 A + B -> C'.
%   [N, species] = from_reactions({'A -> B', 'B -> C', 'C -> A'})
%   Species are ordered by first appearance unless a cell array is given.
%   Used by loop_examples.m (SI Section S2).  Python twin: from_reactions() in python/find_loops.py
if nargin < 2, species = {}; end
coef = cell(1, numel(rxns));
for j = 1:numel(rxns)
    parts = regexp(strtrim(rxns{j}), '\s*(<->|<=>|->|=)\s*', 'split', 'once');
    c = struct('name', {{}}, 'val', []);
    sides = {parts{1}, parts{2}}; sgn = [-1, 1];
    for s = 1:2
        terms = strtrim(strsplit(sides{s}, ' + '));
        for t = 1:numel(terms)
            term = terms{t}; if isempty(term), continue; end
            tok = regexp(term, '^(\d+)\s+(.+)$', 'tokens', 'once');
            if isempty(tok), k = 1; name = term; else, k = str2double(tok{1}); name = strtrim(tok{2}); end
            idx = find(strcmp(c.name, name));
            if isempty(idx), c.name{end + 1} = name; c.val(end + 1) = sgn(s) * k;
            else, c.val(idx) = c.val(idx) + sgn(s) * k; end
            if ~any(strcmp(species, name)), species{end + 1} = name; end %#ok<AGROW>
        end
    end
    coef{j} = c;
end
N = zeros(numel(species), numel(rxns));
for j = 1:numel(rxns)
    for t = 1:numel(coef{j}.name)
        N(strcmp(species, coef{j}.name{t}), j) = coef{j}.val(t);
    end
end
end
