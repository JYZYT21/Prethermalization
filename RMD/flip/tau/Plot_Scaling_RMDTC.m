clear; clc; close all;

csv_file = 'data_tau_scaling_RMDTC1.csv'; 
if ~isfile(csv_file)
    error('未找到文件: %s，请检查文件名', csv_file);
end
data = readtable(csv_file);
omega_pi = data.omega_pi;
tau_cycle_mean = data.tau_mean;
tau_cycle_std  = data.tau_std;

multipolar_order = 1;
alpha_subscript = 1; 

convert_factor = (2^multipolar_order) .* (2 ./ omega_pi);
tau_phys_mean = tau_cycle_mean .* convert_factor;
tau_phys_std  = tau_cycle_std .* convert_factor;

log_omega = log10(omega_pi);
log_tau = log10(tau_phys_mean);
p = polyfit(log_omega, log_tau, 1);
alpha = p(1); 

figure('Position', [150, 150, 700, 450], 'Color', 'w');
hold on; box on;

x_min = min(omega_pi);
x_max = max(omega_pi);
x_mid = (x_min + x_max) / 2; 
x_limit_left = x_min * 0.92;
x_limit_right = x_max * 1.08;

fit_x_plot = linspace(x_limit_left, x_limit_right, 100);
fit_y_plot = 10.^(polyval(p, log10(fit_x_plot)));
plot(fit_x_plot, fit_y_plot, '--k', 'LineWidth', 1.8);

errorbar(omega_pi, tau_phys_mean, tau_phys_std, 'o', ...
    'MarkerSize', 8, 'MarkerEdgeColor', 'b', 'MarkerFaceColor', 'b', ...
    'Color', 'b', 'LineWidth', 1.5, 'CapSize', 7);

set(gca, 'XScale', 'log', 'YScale', 'log');
set(gca, 'TickDir', 'in', 'LineWidth', 2, 'FontSize', 20, ...
    'FontName', 'Times New Roman', 'TickLabelInterpreter', 'latex');
set(gca, 'XMinorTick', 'off', 'YMinorTick', 'off');

y_min_pow = floor(log10(min(tau_phys_mean)));
y_max_pow = ceil(log10(max(tau_phys_mean)));

if (y_max_pow - y_min_pow) < 2
    y_max_pow = y_min_pow + 2;
end

ylim([10^y_min_pow, 10^y_max_pow]);

y_pows = y_min_pow:y_max_pow;
ytick_vals = 10.^y_pows;

yticks(ytick_vals);
yticklabels(arrayfun(@(q) sprintf('$10^{%d}$', q), ...
    y_pows, 'UniformOutput', false));

xlim([x_limit_left, x_limit_right]); 
xticks([x_min, x_mid, x_max]);
xticklabels({sprintf('$%.1f$', x_min), sprintf('$%.1f$', x_mid), sprintf('$%.1f$', x_max)});

xlabel(''); ylabel('');

text(-0.16, 0.75, '$\tau^*$', 'Units', 'normalized', 'FontSize', 24, ...
    'Interpreter', 'latex', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');

text(0.25, -0.15, '$\omega/\pi$', 'Units', 'normalized', 'FontSize', 24, ...
    'Interpreter', 'latex', 'FontWeight', 'bold', 'HorizontalAlignment', 'center');

text(0.04, 0.9, '(d)', 'Units', 'normalized', 'FontSize', 22, ...
    'FontName', 'Times New Roman', 'FontWeight', 'bold');

alpha_text = sprintf('$\\alpha_{%d} = %.2f$', alpha_subscript, alpha);
text(0.65, 0.15, alpha_text, 'Units', 'normalized', 'FontSize', 22, ...
    'Interpreter', 'latex', 'BackgroundColor', 'none');

set(gca, 'Position', [0.18 0.18 0.75 0.75]);