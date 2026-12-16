%% Real data 2 - Fit 2RC parameters per temperature, validate on another run
% Fit:       DST starting at 50 % SoC   (identification data)
% Validate:  DST starting at 80 % SoC   (never seen during the fit)
% The reference SoC is known (coulomb counting from full charge), so the
% voltage model can be fitted on its own, without the filter.
% Cost = voltage RMSE for SoC > 10 % (below that the OCV is very steep and the
% first-order model is poor). fminsearch on log-parameters, 3 starting points.
% Output: results/ecm_calce.mat
clear; clc; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'common'), here);
load(fullfile(here, '..', 'results', 'ocv_calce.mat'), 'temps', 'soc_bp', 'ocv_tbl');

starts = log([0.07 0.02 10 0.02 100;
              0.05 0.01  3 0.03 300;
              0.08 0.03 20 0.01 600]);
opts = optimset('MaxIter', 4000, 'MaxFunEvals', 8000, 'TolX', 1e-5, 'TolFun', 1e-8, 'Display', 'off');

params = zeros(numel(temps), 5);  Cap = zeros(1, numel(temps));
fit_mV = zeros(1, numel(temps));  val_mV = zeros(1, numel(temps));
fig = figure('Name', 'ECM fit', 'Position', [100 100 1000 700]);
for i = 1:numel(temps)
    T = temps(i);
    ocv = make_ocv(soc_bp, ocv_tbl(i,:));
    tr  = calce_dynamic_test(sprintf('DST_%dC_50SOC', T));
    m   = tr.soc > 0.10;
    % tau1 < tau2 is enforced with a penalty so the two branches don't swap
    cost = @(th) masked_rms(simulate_2rc(exp(th), tr.t, tr.I, tr.soc, ocv) - tr.V, m) ...
                 + 1e3*max(0, th(3) - th(5));
    best = inf;
    for s = 1:size(starts, 1)
        [th, fval] = fminsearch(cost, starts(s,:), opts);
        if fval < best, best = fval; th_best = th; end
    end
    params(i,:) = exp(th_best);  Cap(i) = tr.Cref;  fit_mV(i) = 1e3*best;

    va = calce_dynamic_test(sprintf('DST_%dC_80SOC', T));
    Vsim = simulate_2rc(params(i,:), va.t, va.I, va.soc, ocv);
    mv = va.soc > 0.05;
    val_mV(i) = 1e3*rmsv(Vsim(mv) - va.V(mv));

    subplot(numel(temps), 1, i);
    plot(va.t/3600, va.V, 'Color', [0.6 0.6 0.6]); hold on; plot(va.t/3600, Vsim, 'r--');
    ylabel('V [V]'); grid on;
    title(sprintf('%d \\circC - validation on DST from 80 %% SoC: %.1f mV RMS (SoC > 5 %%)', T, val_mV(i)));
    if i == 1, legend('Measured', '2RC model', 'Location', 'southwest'); end
end
xlabel('Time [h]');

fprintf('\n  T [C]  R0 [mOhm]  R1 [mOhm]  tau1 [s]  R2 [mOhm]  tau2 [s]  Cap [Ah]  fit [mV]  val [mV]\n');
for i = 1:numel(temps)
    fprintf('  %4d   %8.1f   %8.1f   %7.1f   %8.1f   %7.0f   %7.3f   %7.1f   %7.1f\n', temps(i), ...
            1e3*params(i,1), 1e3*params(i,2), params(i,3), 1e3*params(i,4), params(i,5), Cap(i), fit_mV(i), val_mV(i));
end
save(fullfile(here, '..', 'results', 'ecm_calce.mat'), 'temps', 'params', 'Cap', 'fit_mV', 'val_mV');
save_fig(fig, 'r02_ecm_validation');

function r = masked_rms(e, m)
r = sqrt(mean(e(m).^2));
end
