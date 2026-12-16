function r = ekf_2rc(d, m, soc_init, tune)
%EKF_2RC SoC EKF with a 2RC model on measured data (non-uniform time step).
%   d    : test from calce_dynamic_test (t, I, V)
%   m    : model struct with fields p = [R0 R1 tau1 R2 tau2], ocv, Q_Ah
%   tune : struct with sV (voltage std incl. model error), qs, qv (per second)
%   State x = [SoC; V_RC1; V_RC2]
if nargin < 4, tune = struct('sV', 0.02, 'qs', 1e-9, 'qv', 1e-6); end
p = m.p;  N = numel(d.t);
x = [soc_init; 0; 0];
P = diag([0.3^2, 0.01^2, 0.01^2]);
Qs = diag([tune.qs, tune.qv, tune.qv]);
R  = tune.sV^2;
r.soc = zeros(1,N);  r.sd = zeros(1,N);  r.V_pred = nan(1,N);
r.soc(1) = x(1);  r.sd(1) = sqrt(P(1,1));
for k = 2:N
    dt = d.t(k) - d.t(k-1);  Ik = d.I(k);
    a1 = exp(-dt/p(3));  a2 = exp(-dt/p(5));
    x = [x(1) - dt*Ik/(3600*m.Q_Ah);
         a1*x(2) + p(2)*(1-a1)*Ik;
         a2*x(3) + p(4)*(1-a2)*Ik];
    A = diag([1, a1, a2]);
    P = A*P*A' + Qs*dt;
    [v_oc, dOCV] = eval_ocv(m.ocv, x(1));
    y = v_oc - p(1)*Ik - x(2) - x(3);
    H = [dOCV, -1, -1];
    S = H*P*H' + R;  K = P*H'/S;
    x = x + K*(d.V(k) - y);
    x(1) = min(max(x(1), 0), 1);
    IKH = eye(3) - K*H;  P = IKH*P*IKH' + K*R*K';
    r.soc(k) = x(1);  r.sd(k) = sqrt(P(1,1));  r.V_pred(k) = y;
end
end
