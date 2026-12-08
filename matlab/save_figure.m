function save_figure(fig, name)
%SAVE_FIGURE  Write output/matlab/figures/<name>.pdf (twin of save_figure in python/common.py).
%   Draws every plot with a full box (all four axis lines, 'box on'), forces the light theme (MATLAB R2025a+
%   follows the desktop's dark mode otherwise) and a white background, then uses exportgraphics
%   (MATLAB R2020a or later) with vector content.
P = project_setup();
try
    theme(fig, 'light');                      % R2025a and later; ignored in older releases
catch
end
set(fig, 'Color', 'w');
set(findall(fig, 'Type', 'axes'), 'Box', 'on');   % full box round every plot (hidden axes stay hidden)
exportgraphics(fig, fullfile(P.figdir, [name '.pdf']), 'ContentType', 'vector', 'BackgroundColor', 'white');
close(fig);
fprintf('wrote output/matlab/figures/%s.pdf\n', name);
end
