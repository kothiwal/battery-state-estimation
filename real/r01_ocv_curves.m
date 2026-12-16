%% Real data 1 - OCV(SoC) curves at 0, 25 and 45 degC (CALCE INR 18650-20R)
% Source: CALCE low-current (C/20) OCV tests, cell SP20-1.
% Output: results/ocv_calce.mat with the OCV breakpoints per temperature.
clear; clc; close all;
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', 'common'), here);

temps = [0 25 45];
ocv_tbl = zeros(numel(temps), 101);
fig = figure('Name', 'OCV', 'Position', [100 100 1000 420]);
for i = 1:numel(temps)
    [z, ocv, v_dis, v_chg] = ocv_from_low_current_test(temps(i));
    ocv_tbl(i,:) = ocv;
    subplot(1,2,1);
    plot(100*z, ocv, 'LineWidth', 1.5, 'DisplayName', sprintf('%d \\circC', temps(i))); hold on;
    if temps(i) == 25
        subplot(1,2,2);
        plot(100*z, v_dis, 'r', 100*z, v_chg, 'b', 100*z, ocv, 'k--', 'LineWidth', 1.2);
        legend('C/20 discharge', 'C/20 charge', 'OCV = mean', 'Location', 'southeast');
        xlabel('SoC [%]'); ylabel('V [V]'); grid on; title('25 \circC: how the OCV is built');
    end
    fprintf('%2d degC: OCV(0%%) = %.3f V, OCV(50%%) = %.3f V, OCV(100%%) = %.3f V, charge/discharge gap at 50%% = %.0f mV\n', ...
            temps(i), ocv(1), ocv(51), ocv(end), 1e3*(v_chg(51) - v_dis(51)));
end
subplot(1,2,1); xlabel('SoC [%]'); ylabel('OCV [V]'); grid on; legend('Location', 'southeast');
title('OCV from C/20 tests');
soc_bp = z;
save(fullfile(here, '..', 'results', 'ocv_calce.mat'), 'temps', 'soc_bp', 'ocv_tbl');
save_fig(fig, 'r01_ocv_curves');
