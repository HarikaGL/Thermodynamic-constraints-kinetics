function P = project_setup()
%PROJECT_SETUP  Shared constants and paths for the MATLAB scripts (twin of python/common.py).
%   P = project_setup() returns a struct with
%     P.root, P.data, P.figdir   folders (figures go to ../output/matlab/figures)
%     P.R, P.RT25, P.RT37        gas constant (kJ mol^-1 K^-1) and RT at 25 and 37 degC
here = fileparts(mfilename('fullpath'));
P.root = fileparts(here);
P.data = fullfile(P.root, 'data');
P.figdir = fullfile(P.root, 'output', 'matlab', 'figures');
if ~exist(P.figdir, 'dir'), mkdir(P.figdir); end
P.R = 8.314462618e-3;
P.RT25 = P.R*298.15;
P.RT37 = P.R*310.15;
end
