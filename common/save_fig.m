function save_fig(fig, name)
%SAVE_FIG Save a figure as PNG into <repo>/figures.
%   The figure is switched to the light theme first, so the saved PNG looks
%   the same whether MATLAB runs in light or dark mode (R2025a+ has themes).
try
    theme(fig, 'light');
catch
    % older MATLAB: no themes, figures are already light
end
drawnow;
root = fileparts(fileparts(mfilename('fullpath')));
out  = fullfile(root, 'figures');
if ~exist(out, 'dir'), mkdir(out); end
exportgraphics(fig, fullfile(out, [name '.png']), 'Resolution', 150, 'BackgroundColor', 'white');
end
