function d = load_calce_csv(name)
%LOAD_CALCE_CSV Load one converted CALCE file from data/calce/<name>.csv
%   d.t [s], d.I [A] (+ = discharge), d.V [V], d.step (Arbin step index, 0 if n/a)
root = fileparts(fileparts(mfilename('fullpath')));
f = fullfile(root, 'data', 'calce', [name '.csv']);
if ~isfile(f)
    error('load_calce_csv:missing', ['%s not found. Download the CALCE INR 18650-20R ' ...
          'files and run tools/convert_calce.py (see README).'], f);
end
m = readmatrix(f, 'NumHeaderLines', 1);
d = struct('t', m(:,1)', 'I', m(:,2)', 'V', m(:,3)', 'step', m(:,4)');
end
