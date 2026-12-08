function [sub, S, v] = read_mansilla(fn)
%READ_MANSILLA  Read data/mansilla2023_figure1.csv (Mansilla et al. 2023, Figure 1 raw data).
%   Semicolon-separated, decimal commas: substrate; S (uM); rate (uM/s); replicate.
%   [sub, S, v] = read_mansilla(fn).  Twin: read_mansilla() in python/common.py
L = splitlines(strtrim(fileread(fn))); L = L(2:end);                 % drop the header line
n = numel(L); sub = cell(n, 1); S = zeros(n, 1); v = zeros(n, 1);
for j = 1:n
    c = strsplit(strtrim(L{j}), ';');
    sub{j} = c{1}; S(j) = str2double(strrep(c{2}, ',', '.')); v(j) = str2double(strrep(c{3}, ',', '.'));
end
end
