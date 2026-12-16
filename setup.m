function setup()
%SETUP Add the project folders to the MATLAB path. Run once per session.
root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'common'), fullfile(root, 'sim'), fullfile(root, 'real'));
fprintf('battery-state-estimation: paths added (%s)\n', root);
end
