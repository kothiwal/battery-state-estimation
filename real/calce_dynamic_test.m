function d = calce_dynamic_test(name)
%CALCE_DYNAMIC_TEST Dynamic-profile part of a CALCE test + reference SoC.
%   Every DST/FUDS/US06 file starts with a CC-CV charge to 4.2 V, a rest, a
%   1 A discharge to 80 % or 50 % SoC, a rest, and then the drive cycle until
%   the 2.5 V cut-off. The reference SoC is coulomb counting from the end of
%   the full charge (SoC = 1) to the cut-off (SoC = 0), so
%       Cref = net Ah discharged from full to cut-off  (usable capacity at that T).
%
%   Returns t (starting at 0), I, V, soc (reference), Cref [Ah], soc0.
r = load_calce_csv(name);
t = r.t; I = r.I; V = r.V; s = r.step;

first_dis = find(I > 0.5, 1);                  % first discharge after the charge
i_full    = find(I(1:first_dis) < -0.005, 1, 'last');   % end of CV charge
dt  = [0, diff(t)];
ah  = cumsum(I.*dt)/3600;  ah = ah - ah(i_full);
Cref = ah(end);
soc  = 1 - ah/Cref;

% the drive cycle is the step that contains both charge and discharge current
steps = unique(s);
for k = 1:numel(steps)
    m = s == steps(k);
    if any(I(m) > 0.1) && any(I(m) < -0.1), break; end
end
i0 = find(s == steps(k), 1);
d = struct('name', name, 't', t(i0:end) - t(i0), 'I', I(i0:end), 'V', V(i0:end), ...
           'soc', soc(i0:end), 'Cref', Cref, 'soc0', soc(i0));
end
