function ocv = make_ocv(soc_bp, ocv_bp)
%MAKE_OCV Build an OCV(SoC) model from breakpoints.
%   The value and the slope come from the SAME shape-preserving (pchip)
%   polynomial, so the EKF measurement function h and its Jacobian H always
%   describe the same curve.
%
%   ocv = make_ocv(soc_bp, ocv_bp)   -> struct used by eval_ocv
soc_bp = soc_bp(:).'; ocv_bp = ocv_bp(:).';
pp = pchip(soc_bp, ocv_bp);
[brk, coefs, ~, order] = unmkpp(pp);
dcoefs = coefs(:, 1:order-1) .* (order-1:-1:1);   % term-wise derivative
ocv.pp    = pp;
ocv.dpp   = mkpp(brk, dcoefs);
ocv.soc_bp = soc_bp;
ocv.ocv_bp = ocv_bp;
end
