clear; clc; close all;
omega_list_pi = [13.0, 52.0, 117.0, 208.0];
colors = [
    0.45 0.00 0.00;  
    0.85 0.10 0.10;  
    0.95 0.40 0.00;  
    0.95 0.75 0.00   
];
figure('Position', [100, 100, 500, 750], 'Color', 'w');
for w_idx = 1:length(omega_list_pi)
    filename = sprintf('data_RMDTC_omega_%.1f.csv', omega_list_pi(w_idx));
    data = readtable(filename);
    
    time_cycles = data.MacroCycle;
    
    idx_odd  = mod(time_cycles, 2) == 1;
    idx_even = mod(time_cycles, 2) == 0;
    
    subplot(3, 1, 1); hold on;
    plot(time_cycles(idx_odd), data.H_eff(idx_odd), '-', 'Color', colors(w_idx,:), 'LineWidth', 1.2);
    plot(time_cycles(idx_even), data.H_eff(idx_even), '-', 'Color', colors(w_idx,:), 'LineWidth', 1.2);
    
    subplot(3, 1, 2); hold on;
    plot(time_cycles(idx_odd), data.Mz(idx_odd), '-', 'Color', colors(w_idx,:), 'LineWidth', 1.2);
    plot(time_cycles(idx_even), data.Mz(idx_even), '-', 'Color', colors(w_idx,:), 'LineWidth', 1.2);
    
    subplot(3, 1, 3); hold on;
    plot(time_cycles, data.Decorrelator, '-', 'Color', colors(w_idx,:), 'LineWidth', 1.2);
end

x_limits = [3, 5*10^7]; 

subplot(3, 1, 1);
set(gca, 'XScale', 'log', 'XLim', x_limits, 'XTickLabel', []); 
set(gca, 'YLim', [0, 0.85], 'YTick', [-0.8, 0, 0.8]);
ylabel('$H_{\mathrm{eff}}$', 'Interpreter', 'latex', 'FontSize', 14);
box on; set(gca, 'TickDir', 'in', 'LineWidth', 1.0, 'FontSize', 12, 'TickLabelInterpreter', 'latex');
text(10, 0.6, '\textbf{(a)}', 'Interpreter', 'latex', 'FontSize', 14);

subplot(3, 1, 2);
set(gca, 'XScale', 'log', 'XLim', x_limits, 'XTickLabel', []);
set(gca, 'YLim', [-1.05, 1.05], 'YTick', [-1, 0, 1]);
ylabel('$M_z$', 'Interpreter', 'latex', 'FontSize', 14);
box on; set(gca, 'TickDir', 'in', 'LineWidth', 1.0, 'FontSize', 12, 'TickLabelInterpreter', 'latex');
text(10, 0, '\textbf{(b)}', 'Interpreter', 'latex', 'FontSize', 14);

subplot(3, 1, 3);
yline(0.9, 'LineStyle', ':', 'Color', [0.2 0.5 1.0], 'LineWidth', 2.0); 
set(gca, 'XScale', 'log', 'XLim', x_limits);
set(gca, 'YLim', [0, 1.05], 'YTick', [0, 0.9, 1]);
xlabel('$t/T$', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('$d$', 'Interpreter', 'latex', 'FontSize', 14);
box on; set(gca, 'TickDir', 'in', 'LineWidth', 1.0, 'FontSize', 12, 'TickLabelInterpreter', 'latex');
text(10, 0.8, '\textbf{(c)}', 'Interpreter', 'latex', 'FontSize', 14);

legend_strs = arrayfun(@(x) sprintf('$\\omega/\\pi = %.1f$', x), omega_list_pi, 'UniformOutput', false);
legend(legend_strs, 'Location', 'southeast', 'FontSize', 10, 'Box', 'off', 'Interpreter', 'latex');