%% Real data 3 - EKF SoC estimation on measured drive cycles
% Model per temperature from r01 (OCV) and r02 (2RC parameters, capacity).
% All test runs below start at ~80 % (or 50 %) SoC; the EKF is started at
% 50 % (or 20 %), i.e. 30 % wrong, and has to find the true SoC from voltage.
% None of these runs was used to identify the model (only DST from 50 % SoC was).
%
% Experiments:
%   A. DST at 0 / 25 / 45 degC with the model of that temperature
%   B. FUDS and US06 at 25 degC (profiles the model has never seen)
%   C. What happens if temperature is ignored: 0 degC run with the 25 degC
%      capacity, and plain coulomb counting with the 25 degC capacity
clear; clc; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'common'), here);
load(fullfile(here, '..', 'results', 'ocv_calce.mat'), 'temps', 'soc_bp', 'ocv_tbl');
load(fullfile(here, '..', 'results', 'ecm_calce.mat'), 'params', 'Cap');

model = @(T) struct('p', params(temps == T, :), 'Q_Ah', Cap(temps == T), ...
                    'ocv', make_ocv(soc_bp, ocv_tbl(temps == T, :)));
tune  = struct('sV', 0.02, 'qs', 1e-9, 'qv', 1e-6);   % sV covers ~10-20 mV model error

runs = { 'DST_0C_80SOC',   0;   'DST_25C_80SOC', 25;   'DST_45C_80SOC', 45;
         'FUDS_25C_80SOC', 25;  'US06_25C_80SOC', 25;
         'FUDS_25C_50SOC', 25;  'US06_25C_50SOC', 25 };

fprintf('\n  %-16s  start  RMSE [%%]  max [%%]  (after first 10 min)\n', 'run');
res = cell(size(runs, 1), 1);
for i = 1:size(runs, 1)
    d = calce_dynamic_test(runs{i,1});
    r = ekf_2rc(d, model(runs{i,2}), d.soc0 - 0.30, tune);
    e = r.soc - d.soc;  m = d.t > 600;
    res{i} = struct('d', d, 'r', r, 'rmse', 100*rmsv(e(m)), 'max', 100*max(abs(e(m))));
    fprintf('  %-16s  %4.0f%%   %6.2f    %6.2f\n', runs{i,1}, 100*d.soc0, res{i}.rmse, res{i}.max);
end

% ---- C. ignoring temperature at 0 degC
d0 = calce_dynamic_test('DST_0C_80SOC');
m0 = model(0);  m0.Q_Ah = Cap(temps == 25);
r0 = ekf_2rc(d0, m0, d0.soc0 - 0.30, tune);  e0 = r0.soc - d0.soc;
cc = d0.soc0 - cumsum(d0.I .* [0, diff(d0.t)])/(3600*Cap(temps == 25));   % perfect start
fprintf('\n  0 degC run, EKF with 25 degC capacity (%.2f Ah instead of %.2f Ah): RMSE %.2f %%\n', ...
        Cap(temps == 25), Cap(temps == 0), 100*rmsv(e0(d0.t > 600)));
fprintf('  0 degC run, coulomb counting with 25 degC capacity, PERFECT start: final error %+.1f %%\n', ...
        100*(cc(end) - d0.soc(end)));

% ---- figures
fig = figure('Name', 'EKF real data', 'Position', [100 100 1000 750]);
show = [2 1 3];                                       % 25, 0, 45 degC DST
for j = 1:3
    k = show(j);  d = res{k}.d;  r = res{k}.r;
    subplot(3,2,2*j-1);
    plot(d.t/3600, 100*d.soc, 'k', 'LineWidth', 1.5); hold on;
    plot(d.t/3600, 100*r.soc, 'b--', 'LineWidth', 1.2);
    ylabel('SoC [%]'); grid on;
    title(sprintf('%s - RMSE %.2f %%', strrep(runs{k,1}, '_', ' '), res{k}.rmse));
    if j == 1, legend('Reference (coulomb count from full)', 'EKF (started 30 % low)'); end
    subplot(3,2,2*j);
    plot(d.t/3600, 100*(r.soc - d.soc), 'b'); hold on;
    plot(d.t/3600, 300*r.sd, 'b:', d.t/3600, -300*r.sd, 'b:');
    ylim([-6 6]); ylabel('Error [%]'); grid on;
end
subplot(3,2,5); xlabel('Time [h]'); subplot(3,2,6); xlabel('Time [h]');
save_fig(fig, 'r03_ekf_dst_temperatures');

fig2 = figure('Name', 'EKF unseen profiles', 'Position', [100 100 1000 500]);
for j = 1:2
    k = 3 + j;  d = res{k}.d;  r = res{k}.r;
    subplot(2,2,j);
    plot(d.t/3600, d.I, 'k'); ylabel('I [A]'); grid on; title(strrep(runs{k,1}, '_', ' '));
    subplot(2,2,2+j);
    plot(d.t/3600, 100*d.soc, 'k', 'LineWidth', 1.5); hold on;
    plot(d.t/3600, 100*r.soc, 'b--', 'LineWidth', 1.2);
    ylabel('SoC [%]'); xlabel('Time [h]'); grid on;
    title(sprintf('RMSE %.2f %%, max %.2f %%', res{k}.rmse, res{k}.max));
end
save_fig(fig2, 'r03_ekf_fuds_us06');
