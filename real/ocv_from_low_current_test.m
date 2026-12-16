function [z, ocv, v_dis, v_chg] = ocv_from_low_current_test(T)
%OCV_FROM_LOW_CURRENT_TEST OCV(SoC) from the CALCE C/20 (0.1 A) test at T degC.
%   The cell is discharged 100 % -> 0 % and charged back at 0.1 A. Each branch
%   is put on its own SoC axis (Ah / total Ah of that branch); the OCV is the
%   average of both, which cancels the small IR drop and most of the hysteresis.
r = load_calce_csv(sprintf('OCV_%dC', T));
z = 0:0.01:1;
v_dis = branch(r, +0.1, z);
v_chg = branch(r, -0.1, z);
ocv = (v_dis + v_chg)/2;
end

function v = branch(r, I_set, z)
[a, b] = longest_run(abs(r.I - I_set) < 0.02);
t = r.t(a:b); I = r.I(a:b); V = r.V(a:b);
ah = [0, cumsum(I(2:end).*diff(t))]/3600;
if I_set > 0, zz = 1 - ah/ah(end); else, zz = ah/ah(end); end
[zz, o] = sort(zz);  [zz, u] = unique(zz);  Vs = V(o);  Vs = Vs(u);
v = interp1(zz, Vs, z, 'linear', 'extrap');
end

function [a, b] = longest_run(mask)
d = diff([false, mask(:)', false]);
starts = find(d == 1);  stops = find(d == -1) - 1;
[~, k] = max(stops - starts);
a = starts(k);  b = stops(k);
end
