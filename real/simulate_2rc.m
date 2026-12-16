function V = simulate_2rc(p, t, I, soc, ocv)
%SIMULATE_2RC Terminal voltage of a 2RC model driven by a known SoC trace.
%   p = [R0 R1 tau1 R2 tau2]. Handles a non-uniform time step (exact ZOH).
N = numel(t);  v1 = zeros(1,N);  v2 = zeros(1,N);
dt = [0, diff(t)];
a1 = exp(-dt/p(3));  a2 = exp(-dt/p(5));
for k = 2:N
    v1(k) = a1(k)*v1(k-1) + p(2)*(1-a1(k))*I(k);
    v2(k) = a2(k)*v2(k-1) + p(4)*(1-a2(k))*I(k);
end
V = eval_ocv(ocv, soc) - p(1)*I - v1 - v2;
end
