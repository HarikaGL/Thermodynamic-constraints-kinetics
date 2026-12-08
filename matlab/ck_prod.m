function p = ck_prod(path, kd, M)
%CK_PROD  Product of creatine-kinase step equilibrium constants along a signed path (negative = reverse).
%   kd: struct of dissociation constants (M.KD or a modified copy); M: ck_model().  Twin: prod() in python/ck_model.py
p = 1;
for s = path
    n = abs(s);
    if M.KIND(n) == 0, K = M.V1/M.V2; elseif M.KIND(n) == 1, K = 1/kd.(M.SYM{n}); else, K = kd.(M.SYM{n}); end
    if s > 0, p = p*K; else, p = p/K; end
end
end
