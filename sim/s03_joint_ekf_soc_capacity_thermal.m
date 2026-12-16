%% Stage 3 - Joint EKF: SoC, capacity (SoH) and core temperature
% Plant: 2RC cell, aged to 91 % of nominal capacity, with a two-node thermal
% model (core / surface). Thermal parameters are the ones identified for a
% 26650 cylindrical cell by Lin et al. (2014), J. Power Sources 257, 1-11.
% Only terminal voltage, current and SURFACE temperature are measured.
%
% EKF state  x = [SoC; V_RC; Q_Ah; T_core; T_surf]
% Measurement y = [V_terminal; T_surf]
%
% Capacity is observable only when the SoC moves a lot, so the profile
% discharges ~85 % of the cell. The core temperature is never measured; the
% filter reconstructs it from the heat generated and the surface reading.
clear; clc; close all;
addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'common'));
rng(3, 'twister');

%% Plant
Q_nom = 2.3;  Q_true = 0.91*Q_nom;  dt = 1;  T_amb = 25;
ocv = make_ocv(0:0.1:1, [3.00 3.50 3.65 3.75 3.80 3.85 3.90 4.00 4.05 4.15 4.20]);
plant = struct('R0',0.015, 'R1',0.008,'C1',1250, 'R2',0.006,'C2',33333, ...
               'Q_Ah',Q_true, 'ocv',ocv, ...
               'aR',-0.01, ...                       % R0 drops 1 %/K
               'dUdT',-0.2e-3, ...                   % entropic OCV slope [V/K]
               'Cc',62.7, 'Cs',4.5, 'Rc',1.94, 'Ru',3.19);   % [J/K J/K K/W K/W]
sI = 0.02;  sV = 0.010;  sT = 0.2;

I  = 2.5*synthetic_profile(Q_nom, 6);  N = numel(I);  t = (0:N-1)*dt;   % peaks at 5C
tr = simulate_cell(plant, I, dt, 1.0, true, T_amb);
I_meas = I + sI*randn(1,N);
V_meas = tr.V + sV*randn(1,N);
T_meas = tr.Ts + sT*randn(1,N);

%% EKF model: 1RC, all parameters 5-10 % off the plant
f = struct('R0',0.016, 'R1',0.013, 'tau',60, 'aR',-0.01, 'dUdT',-0.2e-3, ...
           'Cc',62.7*1.05, 'Cs',4.5*0.95, 'Rc',1.94*1.05, 'Ru',3.19*0.95);
a = exp(-dt/f.tau);

Qn = diag([(sI*dt/(3600*Q_nom))^2 + 1e-9, ...        % SoC  (covers model error)
           (sI*f.R1*(1-a))^2 + 1e-6, ...             % V_RC
           (1e-6)^2, ...                             % capacity: near-constant
           1e-3, 1e-3]);                             % temperatures
Rm = diag([sV^2 + (f.R0*sI)^2, sT^2]);

x = [0.90; 0; Q_nom; T_amb; T_amb];                  % SoC 10 % off, capacity = nominal
P = diag([0.1^2, 0.01^2, (0.1*Q_nom)^2, 1, 1]);

X = zeros(5,N);  SD = zeros(5,N);  X(:,1) = x;  SD(:,1) = sqrt(diag(P));
for k = 2:N
    Ik = I_meas(k);
    soc = x(1); vrc = x(2); q = x(3); Tc = x(4); Ts = x(5);

    % ---- predict: x_k = f(x_{k-1}, I_k)
    R0T  = f.R0*(1 + f.aR*(Tc - 25));
    Qgen = Ik*(R0T*Ik + vrc);                        % irreversible heat [W]
    xp = [ soc - dt*Ik/(3600*q);
           a*vrc + f.R1*(1-a)*Ik;
           q;
           Tc + dt*(Qgen - (Tc-Ts)/f.Rc)/f.Cc;
           Ts + dt*((Tc-Ts)/f.Rc - (Ts-T_amb)/f.Ru)/f.Cs ];

    % Jacobian F = df/dx at x_{k-1}
    F = eye(5);
    F(1,3) = dt*Ik/(3600*q^2);                       % d(-dt*I/q)/dq
    F(2,2) = a;
    F(4,2) = dt*Ik/f.Cc;                             % heat depends on V_RC
    F(4,4) = 1 + dt*(Ik^2*f.R0*f.aR - 1/f.Rc)/f.Cc;  % and on R0(Tc)
    F(4,5) = dt/(f.Rc*f.Cc);
    F(5,4) = dt/(f.Rc*f.Cs);
    F(5,5) = 1 - dt*(1/f.Rc + 1/f.Ru)/f.Cs;
    P = F*P*F' + Qn;

    % ---- update with y = [V; Ts]
    [v_oc, dOCV] = eval_ocv(ocv, xp(1));
    R0T = f.R0*(1 + f.aR*(xp(4) - 25));
    y = [ v_oc + f.dUdT*(xp(4)-25) - R0T*Ik - xp(2);
          xp(5) ];
    H = zeros(2,5);
    H(1,1) = dOCV;
    H(1,2) = -1;
    H(1,4) = f.dUdT - Ik*f.R0*f.aR;                  % dV/dTc = dU/dT - I*dR0/dT
    H(2,5) = 1;

    S = H*P*H' + Rm;  K = (P*H')/S;
    x = xp + K*([V_meas(k); T_meas(k)] - y);
    x(1) = min(max(x(1), 0), 1);
    x(3) = min(max(x(3), 0.5*Q_nom), 1.2*Q_nom);
    IKH = eye(5) - K*H;  P = IKH*P*IKH' + K*Rm*K';  % Joseph form

    X(:,k) = x;  SD(:,k) = sqrt(diag(P));
end

%% Results
e_soc = X(1,:) - tr.soc;  idx = t >= 300;
fprintf('\nStage 3 - joint SoC / capacity / thermal EKF\n');
fprintf('  SoC RMSE after 300 s  : %.2f %%   inside 3-sigma: %.1f %%\n', ...
        100*rmsv(e_soc(idx)), 100*mean(abs(e_soc) < 3*SD(1,:)));
fprintf('  Capacity: true %.3f Ah, start %.3f Ah, final estimate %.3f Ah (%+.2f %%)\n', ...
        Q_true, Q_nom, X(3,end), 100*(X(3,end)/Q_true - 1));
fprintf('  Max core-surface gradient: %.2f K\n', max(tr.Tc - tr.Ts));
fprintf('  Core temp RMSE: EKF %.2f K  vs. using the surface sensor as core temp %.2f K\n', ...
        rmsv(X(4,:) - tr.Tc), rmsv(T_meas - tr.Tc));

fig = figure('Name', 'Stage 3', 'Position', [100 100 950 750]);
subplot(4,1,1);
plot(t/60, I, 'k'); ylabel('I [A]'); grid on; title('Load (peaks at 5C)');
subplot(4,1,2);
plot(t/60, 100*e_soc, 'b'); hold on; plot(t/60, 300*SD(1,:), 'b:', t/60, -300*SD(1,:), 'b:');
ylim([-5 5]); ylabel('SoC error [%]'); grid on; legend('EKF error', '\pm3\sigma');
subplot(4,1,3);
plot(t/60, Q_true*ones(1,N), 'k', 'LineWidth', 1.5); hold on;
plot(t/60, X(3,:), 'r--', 'LineWidth', 1.2);
plot(t/60, X(3,:) + 3*SD(3,:), 'r:', t/60, X(3,:) - 3*SD(3,:), 'r:');
ylabel('Capacity [Ah]'); grid on; legend('True (91 % SoH)', 'EKF', '\pm3\sigma');
subplot(4,1,4);
plot(t/60, tr.Tc, 'k', 'LineWidth', 1.4); hold on; plot(t/60, X(4,:), 'r--', 'LineWidth', 1.2);
plot(t/60, T_meas, 'Color', [0.6 0.6 0.6]);
ylabel('T [\circC]'); xlabel('Time [min]'); grid on;
legend('True core', 'EKF core', 'Measured surface', 'Location', 'northwest');
save_fig(fig, 's03_joint_ekf');
