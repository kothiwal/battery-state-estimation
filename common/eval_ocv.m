function [v, dv] = eval_ocv(ocv, soc)
%EVAL_OCV OCV [V] and dOCV/dSoC [V/1] at the given SoC (clamped to [0,1]).
s  = min(max(soc, 0), 1);
v  = ppval(ocv.pp, s);
if nargout > 1
    dv = ppval(ocv.dpp, s);
end
end
