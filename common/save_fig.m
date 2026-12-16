function save_fig(fig, name)
%SAVE_FIG Save a figure as PNG into <repo>/figures.
root = fileparts(fileparts(mfilename('fullpath')));
out  = fullfile(root, 'figures');
if ~exist(out, 'dir'), mkdir(out); end
exportgraphics(fig, fullfile(out, [name '.png']), 'Resolution', 150);
end
