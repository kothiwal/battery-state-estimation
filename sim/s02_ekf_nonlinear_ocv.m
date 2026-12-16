%% Stage 2 - EKF with a nonlinear OCV curve and an imperfect model
% The "plant" is a 2RC cell (fast + slow diffusion branch) with an NMC-like
% OCV curve. The EKF only has a 1RC model with slightly wrong parameters -
% as in practice, where the estimator model is always simpler than the cell.
%
% State x = [SoC; V_RC], measurement y = terminal voltage.
% h(x) = OCV(SoC) - R0*I - V_RC,  H = [dOCV/dSoC, -1]
% OCV and dOCV/dSoC come from the same pchip polynomial (make_ocv).
clear; clc; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(2, 'twister');

%% Cell (plant) and sensor
Q_Ah = 2.3;  dt = 1;
ocv = make_ocv(0:0.1:1, [3.00 3.50 3.65 3.75 3.80 3.85 3.90 4.00 4.05 4.15 4.20]);
plant = struct('R0',0.015, 'R1',0.008,'C1',1250, 'R2',0.006,'C2',33333, ...
               'Q_Ah',Q_Ah, 'ocv',ocv);              % tau1 = 10 s, tau2 = 200 s
sI = 0.02;  sV = 0.010;

I  = synthetic_profile(Q_Ah, 14);  N = numel(I);  t = (0:N-1)*dt;
tr = simulate_cell(plant, I, dt, 1.0);
I_meas = I + sI*randn(1,N);
V_meas = tr.V + sV*randn(1,N);

%% EKF model: 1RC, parameters deliberately a bit off
R0 = 0.016;  R1 = 0.013;  tau = 60;  a = exp(-dt/tau);
Qn = diag([(sI*dt/(3600*Q_Ah))^2 + 1e-10, (sI*R1*(1-a))^2 + 1e-7]);
R  = sV^2 + (R0*sI)^2;
x  = [0.90; 0];                                      % 10 % SoC error at start
P  = diag([0.1^2, 0.01^2]);

soc_est = zeros(1,N); sd = zeros(1,N); V_pred = nan(1,N);
soc_est(1) = x(1);  sd(1) = sqrt(P(1,1));
for k = 2:N
    % predict (linear in this model)
    x = [x(1) - dt*I_meas(k)/(3600*Q_Ah);  a*x(2) + R1*(1-a)*I_meas(k)];
    A = diag([1, a]);
    P = A*P*A' + Qn;
    % update
    [v_oc, dOCV] = eval_ocv(ocv, x(1));
    y = v_oc - R0*I_meas(k) - x(2);
    H = [dOCV, -1];
    S = H*P*H' + R;  K = P*H'/S;
    x = x + K*(V_meas(k) - y);
    x(1) = min(max(x(1), 0), 1);
    IKH = eye(2) - K*H;  P = IKH*P*IKH' + K*R*K';   % Joseph form
    soc_est(k) = x(1);  sd(k) = sqrt(P(1,1));  V_pred(k) = y;
end
soc_cc = coulomb_count(I_meas, dt, Q_Ah, 0.90);

%% Results
e = soc_est - tr.soc;  idx = t >= 300;
fprintf('\nStage 2 - EKF, nonlinear OCV, 1RC filter on a 2RC plant\n');
fprintf('  SoC RMSE after 300 s : %.2f %%  (max %.2f %%)\n', 100*rmsv(e(idx)), 100*max(abs(e(idx))));
fprintf('  Inside 3-sigma       : %.1f %%\n', 100*mean(abs(e) < 3*sd));
fprintf('  Coulomb counting     : final error %+.2f %%\n', 100*(soc_cc(end) - tr.soc(end)));
fprintf('  Voltage residual RMS : %.1f mV\n', 1e3*rmsv(V_meas(idx) - V_pred(idx)));

fig = figure('Name', 'Stage 2', 'Position', [100 100 900 650]);
subplot(3,1,1);
plot(t/60, V_meas, 'Color', [0.6 0.6 0.6]); hold on; plot(t/60, V_pred, 'm--');
ylabel('V [V]'); grid on; legend('Measured', 'EKF predicted'); title('Terminal voltage');
subplot(3,1,2);
plot(t/60, 100*tr.soc, 'k', 'LineWidth', 1.5); hold on;
plot(t/60, 100*soc_cc, 'Color', [0.85 0.33 0.1]); plot(t/60, 100*soc_est, 'b--', 'LineWidth', 1.2);
ylabel('SoC [%]'); grid on; legend('True', 'Coulomb counting', 'EKF', 'Location', 'southwest');
subplot(3,1,3);
plot(t/60, 100*e, 'b'); hold on; plot(t/60, 300*sd, 'b:', t/60, -300*sd, 'b:');
ylim([-5 5]); ylabel('SoC error [%]'); xlabel('Time [min]'); grid on;
legend('EKF error', '\pm3\sigma');
save_fig(fig, 's02_ekf_nonlinear_ocv');
