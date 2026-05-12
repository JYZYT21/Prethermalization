clear; clc; close all;

target_omega_pi = 6.0;
filename = sprintf('data_RMDTC_omega_%.1f.csv', target_omega_pi);

if ~isfile(filename)
    error('未找到数据文件: %s', filename);
end

data = readtable(filename);
time_cycles = data.MacroCycle; 
Mz = data.Mz;

dense_end_idx = find(diff(time_cycles) > 1, 1, 'first');
if isempty(dense_end_idx)
    dense_end_idx = length(time_cycles);
end

d_threshold = 0.9;
cross_idx = find(data.Decorrelator > d_threshold, 1, 'first');
if isempty(cross_idx)
    safe_end = dense_end_idx;
else
    safe_end = min(dense_end_idx, cross_idx - 1);
end

t_valid = time_cycles(1:safe_end);
Mz_valid = Mz(1:safe_end);

[pxx, f] = plomb(Mz_valid, t_valid);
omega_k_pi = 2 * f;

figure('Position', [300, 300, 600, 400], 'Color', 'w');
hold on; box on;

plot(omega_k_pi, pxx, 'LineWidth', 1.8, 'Color', [0.1, 0.4, 0.8]);

xline(1.0, '--r', 'Subharmonic Peak', 'LineWidth', 2.0, ...
    'LabelOrientation', 'horizontal', 'LabelVerticalAlignment', 'bottom', ...
    'FontSize', 12, 'FontWeight', 'bold');

set(gca, 'TickDir', 'in', 'LineWidth', 1.2, 'FontSize', 12);
xlim([0, 2]); 
xlabel('\omega_k / \pi', 'FontSize', 15, 'FontWeight', 'bold');
ylabel('Power Spectral Density', 'FontSize', 15, 'FontWeight', 'bold');
title(sprintf('Fourier Spectrum of Prethermal DTC (\\omega = %.1f\\pi)', target_omega_pi), ...
    'FontSize', 14);

grid on;