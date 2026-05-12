clear; clc; close all;
omega_list_pi = [0.8, 1.0, 1.2, 1.4];
colors = [
    0.45  0.00  0.00;  
    0.85  0.10  0.10;  
    0.95  0.40  0.00; 
    0.95  0.75  0.00  
];
figure('Position', [100, 100, 500, 750]); 
for w_idx = 1:length(omega_list_pi)
    filename = sprintf('data_omega_%.2f.csv', omega_list_pi(w_idx));
    data = readtable(filename);
    
    record_n = data.Cycle;
    odd_idx = mod(record_n, 2) == 1;
    even_idx = mod(record_n, 2) == 0;
    
    time_odd = 2 * record_n(odd_idx);
    time_even = 2 * record_n(even_idx);
    
    subplot(3, 1, 1); hold on;
    plot(time_odd, data.H_eff(odd_idx), '-', 'Color', colors(w_idx,:), 'LineWidth', 1.2);
    plot(time_even, data.H_eff(even_idx), '-', 'Color', colors(w_idx,:), 'LineWidth', 1.2);
    
    subplot(3, 1, 2); hold on;
    plot(time_odd, data.Mz(odd_idx), '-', 'Color', colors(w_idx,:), 'LineWidth', 1.2);
    plot(time_even, data.Mz(even_idx), '-', 'Color', colors(w_idx,:), 'LineWidth', 1.2);
    
    subplot(3, 1, 3); hold on;
    plot(time_even, data.Decorrelator(even_idx), '-', 'Color', colors(w_idx,:), 'LineWidth', 1.2);
end

x_limits = [3, 10^7]; 
subplot(3, 1, 1);
set(gca, 'XScale', 'log', 'XLim', x_limits, 'XTickLabel', []); 
set(gca, 'YLim', [0, 0.85], 'YTick', [0, 0.8]);
ylabel('$H_{\mathrm{eff}}$', 'Interpreter', 'latex', 'FontSize', 14);
box on; set(gca, 'TickDir', 'in', 'LineWidth', 1.0, 'TickLabelInterpreter', 'latex');
text(10, 0.15, '\textbf{(a)}', 'Interpreter', 'latex', 'FontSize', 14);

subplot(3, 1, 2);
set(gca, 'XScale', 'log', 'XLim', x_limits, 'XTickLabel', []);
set(gca, 'YLim', [-0.9, 0.9], 'YTick', [-0.8, 0, 0.8]);
ylabel('$M_z$', 'Interpreter', 'latex', 'FontSize', 14);
box on; set(gca, 'TickDir', 'in', 'LineWidth', 1.0, 'TickLabelInterpreter', 'latex');
text(10, -0.1, '\textbf{(b)}', 'Interpreter', 'latex', 'FontSize', 14);

subplot(3, 1, 3);
yline(0.9, 'LineStyle', ':', 'Color', [0.2 0.5 1.0], 'LineWidth', 2.0); 
set(gca, 'XScale', 'log', 'XLim', x_limits);
set(gca, 'YLim', [0, 1.05], 'YTick', [0, 0.9, 1]);
xlabel('$t/T$', 'Interpreter', 'latex', 'FontSize', 14);
ylabel('$d$', 'Interpreter', 'latex', 'FontSize', 14);
box on; set(gca, 'TickDir', 'in', 'LineWidth', 1.0, 'TickLabelInterpreter', 'latex');
text(10, 0.8, '\textbf{(c)}', 'Interpreter', 'latex', 'FontSize', 14);