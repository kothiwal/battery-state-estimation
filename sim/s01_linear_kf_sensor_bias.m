%% Stage 1 - Linear Kalman filter, and why plain coulomb counting drifts
% Cell model: 1RC equivalent circuit with a LINEAR OCV (OCV = 3.0 + 1.2*SoC),
% so the whole problem is linear and a standard Kalman filter applies.
%
% The current sensor has a 50 mA offset (bias) plus noise, and the initial
% SoC guess is 10 % off. Three estimators are compared:
%   1. Coulomb counting           - never corrects the initial error, and the
%                                   bias integrates into a growing drift
%   2. KF  x = [SoC; V_RC]        - voltage feedback removes most of it, but
%                                   the bias is unmodelled -> steady offset and
%                                   an over-confident covariance
%   3. KF  x = [SoC; V_RC; bias]  - the bias is estimated as a state
clear; clc; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(1, 'twister');                                   % reproducible noise

%% Parameters
Q_Ah = 2.3;  dt = 1;
R0 = 0.015;  R1 = 0.010;  C1 = 2400;                 % [Ohm, Ohm, F]
ocv0 = 3.0;  ocv1 = 1.2;                             % OCV = ocv0 + ocv1*SoC
I_bias = 0.05;  sI = 0.02;  sV = 0.010;              % sensor errors [A, A, V]

I = synthetic_profile(Q_Ah, 14);  N = numel(I);  t = (0:N-1)*dt;
a = exp(-dt/(R1*C1));                                % exact ZOH RC pole

%% Ground truth
soc = zeros(1,N); vrc = zeros(1,N); V = zeros(1,N);
soc(1) = 1.0;  V(1) = ocv0 + ocv1*soc(1);
for k = 2:N
    vrc(k) = a*vrc(k-1) + R1*(1-a)*I(k);
    soc(k) = soc(k-1) - dt*I(k)/(3600*Q_Ah);
    V(k)   = ocv0 + ocv1*soc(k) - R0*I(k) - vrc(k);
end

%% Measurements (generated once, before any filter runs)
I_meas = I + I_bias + sI*randn(1,N);
V_meas = V + sV*randn(1,N);

%% 1) Coulomb counting from a wrong initial SoC
soc_cc = coulomb_count(I_meas, dt, Q_Ah, 0.90);

%% 2) + 3) Kalman filters
cfg = struct('Q_Ah',Q_Ah,'dt',dt,'a',a,'R0',R0,'R1',R1,'ocv0',ocv0,'ocv1',ocv1,'sI',sI,'sV',sV);
res2 = run_kf(cfg, I_meas, V_meas, false);
res3 = run_kf(cfg, I_meas, V_meas, true);

%% Results
e_cc = soc_cc - soc;  e2 = res2.soc - soc;  e3 = res3.soc - soc;
idx = t >= 300;                                      % after initial convergence
fprintf('\nStage 1 - linear KF (RMSE after 300 s, final error)\n');
fprintf('  Coulomb counting : %6.2f %%   final %+6.2f %%\n', 100*rmsv(e_cc(idx)), 100*e_cc(end));
fprintf('  KF [SoC,Vrc]     : %6.2f %%   final %+6.2f %%   inside 3-sigma: %5.1f %%\n', ...
        100*rmsv(e2(idx)), 100*e2(end), 100*mean(abs(e2) < 3*res2.sd));
fprintf('  KF [SoC,Vrc,b]   : %6.2f %%   final %+6.2f %%   inside 3-sigma: %5.1f %%\n', ...
        100*rmsv(e3(idx)), 100*e3(end), 100*mean(abs(e3) < 3*res3.sd));
fprintf('  Estimated current bias: %.1f mA (true %.1f mA)\n', 1e3*res3.bias(end), 1e3*I_bias);

fig = figure('Name', 'Stage 1', 'Position', [100 100 900 650]);
subplot(3,1,1);
plot(t/60, I, 'k'); ylabel('I [A]'); grid on; title('Load profile (+ = discharge)');
subplot(3,1,2);
plot(t/60, 100*soc, 'k', 'LineWidth', 1.5); hold on;
plot(t/60, 100*soc_cc, 'Color', [0.85 0.33 0.1]);
plot(t/60, 100*res2.soc, 'b--'); plot(t/60, 100*res3.soc, 'g-.', 'LineWidth', 1.2);
ylabel('SoC [%]'); grid on;
legend('True', 'Coulomb counting', 'KF [SoC, V_{RC}]', 'KF [SoC, V_{RC}, bias]', 'Location', 'southwest');
subplot(3,1,3);
plot(t/60, 100*e_cc, 'Color', [0.85 0.33 0.1]); hold on;
plot(t/60, 100*e2, 'b'); plot(t/60, 100*e3, 'g');
plot(t/60, 300*res3.sd, 'g:', t/60, -300*res3.sd, 'g:');
ylim([-15 5]); ylabel('SoC error [%]'); xlabel('Time [min]'); grid on;
legend('Coulomb counting', 'KF 2-state', 'KF 3-state', '\pm3\sigma (3-state)', 'Location', 'southwest');
save_fig(fig, 's01_linear_kf');

%% ---------------------------------------------------------------------
function r = run_kf(c, I_meas, V_meas, with_bias)
% Linear KF. State: [SoC; V_RC] or [SoC; V_RC; current-sensor bias].
% The model current is I_meas - bias, so the bias enters A, B and H.
Q_Ah = c.Q_Ah; dt = c.dt; a = c.a; R0 = c.R0; R1 = c.R1;
ocv0 = c.ocv0; ocv1 = c.ocv1; sI = c.sI; sV = c.sV;
N = numel(I_meas);  n = 2 + with_bias;

A = eye(n);  A(2,2) = a;
B = [-dt/(3600*Q_Ah); R1*(1-a)];
H = [ocv1, -1];
if with_bias
    A(1,3) = dt/(3600*Q_Ah);   A(2,3) = -R1*(1-a);
    B = [B; 0];                H = [H, R0];
end
% Process noise: current-sensor noise propagated through the model
q = [(sI*dt/(3600*Q_Ah))^2, (sI*R1*(1-a))^2 + 1e-8];
if with_bias, q = [q, 1e-9]; end                     % bias: slow random walk
Qn = diag(q);
R  = sV^2 + (R0*sI)^2;                               % voltage + current noise through R0

x = [0.90; 0; zeros(n-2,1)];
P = diag([0.1^2, 0.01^2, 0.1^2*ones(1,n-2)]);
r.soc = zeros(1,N); r.sd = zeros(1,N); r.bias = zeros(1,N);
r.soc(1) = x(1); r.sd(1) = sqrt(P(1,1));
for k = 2:N
    x = A*x + B*I_meas(k);                           % predict
    P = A*P*A' + Qn;
    b = 0; if with_bias, b = x(3); end
    y = ocv0 + ocv1*x(1) - R0*(I_meas(k) - b) - x(2);
    S = H*P*H' + R;  K = P*H'/S;                     % update
    x = x + K*(V_meas(k) - y);
    IKH = eye(n) - K*H;
    P = IKH*P*IKH' + K*R*K';                         % Joseph form
    r.soc(k) = x(1);  r.sd(k) = sqrt(P(1,1));
    if with_bias, r.bias(k) = x(3); end
end
end
