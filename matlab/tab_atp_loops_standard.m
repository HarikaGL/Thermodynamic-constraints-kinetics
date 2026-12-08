%TAB_ATP_LOOPS_STANDARD  SI Section S5.1, Table S6: standard free energies (25 degC) of the two
%   phosphorylation-dephosphorylation loops of upper glucose metabolism, K' = exp(-dG0'/RT).
%   Python twin: python/tab_atp_loops_standard.py
P = project_setup();
names = {'hexokinase', 'glucose-6-phosphatase', 'phosphofructokinase-1', 'fructose-1,6-bisphosphatase', 'ATP hydrolysis'};
dG0 = [-16.7 -13.8 -14.2 -16.3 -30.5];
K = exp(-dG0/P.RT25);
fprintf('Table: K'' = exp(-dG0''/RT), 25 C\n');
for i = 1:5, fprintf('  %-28s dG0'' = %6.1f kJ/mol   K'' = %.3g\n', names{i}, dG0(i), K(i)); end
fprintf('  loop checks: K_HK K_G6Pase = %.3g, K_PFK K_FBPase = %.3g, K_ATP = %.3g\n', K(1)*K(2), K(3)*K(4), K(5));
