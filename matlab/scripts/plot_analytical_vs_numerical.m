%% Plot Analytical vs Numerical Derivatives Comparison
% Analyzes computational and accuracy trade-offs between derivative methods

clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths;


fprintf('=== ANALYTICAL vs NUMERICAL DERIVATIVES ANALYSIS ===\n');

%% Load Data
try
    % Load summary data
    summary_data = readtable(data_path('analytical_vs_numerical_summary.csv'));
    fprintf('Loaded summary data for %d derivative methods\n', height(summary_data));
    
    % Load detailed timing data
    try
        detailed_data = readtable(data_path('analytical_vs_numerical_detailed.csv'));
        fprintf('Loaded detailed timing data with %d data points\n', height(detailed_data));
        has_detailed_data = true;
    catch
        fprintf('No detailed timing data found - using summary only\n');
        has_detailed_data = false;
    end
    
catch ME
    error('Could not load data files. Please run analytical_vs_numerical_derivatives.cpp first!\nError: %s', ME.message);
end

%% Data Processing
methods = summary_data.method;
uses_numerical = logical(summary_data.uses_numerical_diff);
avg_solve_times = summary_data.avg_solve_time_ms;
total_sim_times = summary_data.total_simulation_time_ms;
avg_costs = summary_data.avg_cost;
final_norms = summary_data.final_state_norm;
converged = logical(summary_data.converged);

fprintf('Methods compared: %s\n', strjoin(methods, ', '));

% Find analytical and numerical results
analytical_idx = find(~uses_numerical);
numerical_idx = find(uses_numerical);

if isempty(analytical_idx) || isempty(numerical_idx)
    error('Missing analytical or numerical results!');
end

% Color scheme
colors = [
    0.2, 0.6, 0.2;  % Green - Analytical
    0.8, 0.2, 0.2;  % Red - Numerical
];

%% Main Comparison Figure
figure('Position', [100, 100, 1600, 1000]);

% Plot 1: Timing Comparison
subplot(1, 2, 1);
bar(1:2, avg_solve_times, 'FaceColor', 'flat', 'CData', colors);
set(gca, 'XTickLabel', {'Analytical', 'Numerical'},'FontSize',20);
ylabel('Average Solve Time (ms)','FontSize',20);
title('Solve Time Comparison','FontSize',20);
grid on;

% Add speedup annotation
if length(avg_solve_times) >= 2
    speedup = avg_solve_times(numerical_idx) / avg_solve_times(analytical_idx);
    % text(1.5, max(avg_solve_times) * 0.8, sprintf('%.1fx slower', speedup), ...
    %      'HorizontalAlignment', 'center', 'FontSize', 12, 'FontWeight', 'bold', ...
    %      'BackgroundColor', 'white');
end

% % Plot 2: Total Simulation Time
% subplot(2, 3, 2);
% bar(1:2, total_sim_times/1000, 'FaceColor', 'flat', 'CData', colors);
% set(gca, 'XTickLabel', {'Analytical', 'Numerical'});
% ylabel('Total Simulation Time (s)');
% title('Total Computation Time');
% grid on;
% 
% % Plot 3: Cost Comparison
% subplot(2, 3, 3);
% bar(1:2, avg_costs, 'FaceColor', 'flat', 'CData', colors);
% set(gca, 'XTickLabel', {'Analytical', 'Numerical'});
% ylabel('Average Cost');
% title('Solution Quality (Cost)');
% grid on;
% set(gca, 'YScale', 'log');
% 
% % Plot 4: Accuracy Comparison
% subplot(2, 3, 4);
% bar(1:2, final_norms, 'FaceColor', 'flat', 'CData', colors);
% set(gca, 'XTickLabel', {'Analytical', 'Numerical'});
% ylabel('Final State Norm');
% title('Final Accuracy');
% grid on;
% set(gca, 'YScale', 'log');
% 
% % Plot 5: Real-time Performance
% subplot(2, 3, 5);
% frequencies = 1000 ./ avg_solve_times;  % Convert to Hz
% bar(1:2, frequencies, 'FaceColor', 'flat', 'CData', colors);
% set(gca, 'XTickLabel', {'Analytical', 'Numerical'});
% ylabel('Control Frequency (Hz)');
% title('Real-time Capability');
% grid on;
% 
% % Add frequency capability annotations
% control_freq_thresholds = [50, 100];
% for i = 1:length(control_freq_thresholds)
%     yline(control_freq_thresholds(i), '--k', sprintf('%d Hz', control_freq_thresholds(i)), 'LineWidth', 1);
% end
% 
% % Plot 6: Success Rate
% subplot(2, 3, 6);
% success_rate = double(converged) * 100;
% bar(1:2, success_rate, 'FaceColor', 'flat', 'CData', colors);
% set(gca, 'XTickLabel', {'Analytical', 'Numerical'});
% ylabel('Success Rate (%)');
% title('Convergence Success');
% ylim([0, 120]);
% grid on;
% 
% % Add success labels
% for i = 1:length(converged)
%     if converged(i)
%         text(i, 50, 'SUCCESS', 'HorizontalAlignment', 'center', ...
%              'FontWeight', 'bold', 'Color', 'green', 'FontSize', 10);
%     else
%         text(i, 50, 'FAILED', 'HorizontalAlignment', 'center', ...
%              'FontWeight', 'bold', 'Color', 'red', 'FontSize', 10);
%     end
% end
% 
% sgtitle('Analytical vs Numerical Derivatives Comparison', 'FontSize', 16, 'FontWeight', 'bold');
% saveas(gcf, 'analytical_vs_numerical_comparison.png');
% fprintf('Saved: analytical_vs_numerical_comparison.png\n');

%% Detailed Timing Analysis
if has_detailed_data
    fprintf('\n=== DETAILED TIMING ANALYSIS ===\n');
    
    % figure('Position', [200, 200, 1400, 1000]);
    
    % Extract timing data for each method
    analytical_data = detailed_data(~logical(detailed_data.uses_numerical_diff), :);
    numerical_data = detailed_data(logical(detailed_data.uses_numerical_diff), :);
    
    % Plot 1: Solve time evolution
    subplot(1, 2, 2);
    if height(analytical_data) > 0
        plot(analytical_data.iteration, analytical_data.solve_time_ms, 'Color', colors(1, :), 'LineWidth', 1.5, 'DisplayName', 'Analytical');
        hold on;
    end
    if height(numerical_data) > 0
        plot(numerical_data.iteration, numerical_data.solve_time_ms, 'Color', colors(2, :), 'LineWidth', 1.5, 'DisplayName', 'Numerical');
    end
    xlabel('NMPC Iteration','FontSize',20);
    ylabel('Solve Time (ms)','FontSize',20);
    title('Solve Time Evolution','FontSize',20);
    legend('Location', 'best',"FontSize",15);
    grid on;
    hold off;
    
    % Plot 2: Cost evolution
    % subplot(2, 3, 2);
    % if height(analytical_data) > 0
    %     semilogy(analytical_data.iteration, analytical_data.cost, 'Color', colors(1, :), 'LineWidth', 1.5, 'DisplayName', 'Analytical');
    %     hold on;
    % end
    % if height(numerical_data) > 0
    %     semilogy(numerical_data.iteration, numerical_data.cost, 'Color', colors(2, :), 'LineWidth', 1.5, 'DisplayName', 'Numerical');
    % end
    % xlabel('NMPC Iteration');
    % ylabel('Cost');
    % title('Cost Evolution');
    % legend('Location', 'best');
    % grid on;
    % hold off;
    % 
    % % Plot 3: Timing distribution - Analytical
    % subplot(2, 3, 3);
    % if height(analytical_data) > 0
    %     histogram(analytical_data.solve_time_ms, 30, 'Normalization', 'probability', ...
    %              'FaceColor', colors(1, :), 'FaceAlpha', 0.7);
    %     mean_analytical = mean(analytical_data.solve_time_ms);
    %     xline(mean_analytical, 'r-', 'LineWidth', 2, 'Label', sprintf('Mean: %.2f ms', mean_analytical));
    % end
    % xlabel('Solve Time (ms)');
    % ylabel('Probability');
    % title('Analytical - Timing Distribution');
    % legend('Location', 'best');
    % grid on;
    % 
    % % Plot 4: Timing distribution - Numerical
    % subplot(2, 3, 4);
    % if height(numerical_data) > 0
    %     histogram(numerical_data.solve_time_ms, 30, 'Normalization', 'probability', ...
    %              'FaceColor', colors(2, :), 'FaceAlpha', 0.7);
    %     mean_numerical = mean(numerical_data.solve_time_ms);
    %     xline(mean_numerical, 'r-', 'LineWidth', 2, 'Label', sprintf('Mean: %.2f ms', mean_numerical));
    % end
    % xlabel('Solve Time (ms)');
    % ylabel('Probability');
    % title('Numerical - Timing Distribution');
    % legend('Location', 'best');
    % grid on;
    % 
    % % Plot 5: Direct comparison scatter
    % subplot(2, 3, 5);
    % if height(analytical_data) > 0 && height(numerical_data) > 0
    %     min_length = min(height(analytical_data), height(numerical_data));
    %     scatter(analytical_data.solve_time_ms(1:min_length), ...
    %            numerical_data.solve_time_ms(1:min_length), ...
    %            20, 'filled');
    % 
    %     % Add diagonal line
    %     max_time = max([analytical_data.solve_time_ms; numerical_data.solve_time_ms]);
    %     plot([0, max_time], [0, max_time], 'k--', 'LineWidth', 1);
    % 
    %     xlabel('Analytical Solve Time (ms)');
    %     ylabel('Numerical Solve Time (ms)');
    %     title('Direct Timing Comparison');
    %     axis equal;
    %     grid on;
    % end
    % 
    % % Plot 6: Speedup analysis
    % subplot(2, 3, 6);
    % if height(analytical_data) > 0 && height(numerical_data) > 0
    %     % Calculate rolling average speedup
    %     window_size = 50;
    %     if min_length > window_size
    %         analytical_rolling = movmean(analytical_data.solve_time_ms(1:min_length), window_size);
    %         numerical_rolling = movmean(numerical_data.solve_time_ms(1:min_length), window_size);
    %         speedup_rolling = numerical_rolling ./ analytical_rolling;
    % 
    %         plot(1:min_length, speedup_rolling, 'LineWidth', 2);
    %         xlabel('NMPC Iteration');
    %         ylabel('Speedup Factor (Numerical/Analytical)');
    %         title('Rolling Speedup Analysis');
    %         yline(1, 'k--', 'Equal Performance', 'LineWidth', 1);
    %         grid on;
    %     else
    %         text(0.5, 0.5, 'Insufficient data for rolling analysis', ...
    %              'HorizontalAlignment', 'center', 'Units', 'normalized');
    %     end
    % end
    % 
    sgtitle('Analytical vs Numerical Gradients', 'FontSize', 20, 'FontWeight', 'bold');
    % saveas(gcf, 'analytical_vs_numerical_detailed.png');
    % fprintf('Saved: analytical_vs_numerical_detailed.png\n');
end

%% Performance Metrics Summary
fprintf('\n=== PERFORMANCE SUMMARY ===\n');

if length(avg_solve_times) >= 2 && all(converged)
    analytical_time = avg_solve_times(analytical_idx);
    numerical_time = avg_solve_times(numerical_idx);
    
    analytical_cost = avg_costs(analytical_idx);
    numerical_cost = avg_costs(numerical_idx);
    
    analytical_norm = final_norms(analytical_idx);
    numerical_norm = final_norms(numerical_idx);
    
    % Performance metrics
    speedup_factor = numerical_time / analytical_time;
    cost_difference = abs(numerical_cost - analytical_cost) / analytical_cost * 100;
    accuracy_difference = abs(numerical_norm - analytical_norm);
    
    fprintf('%-25s %-15s %-15s %-10s\n', 'Metric', 'Analytical', 'Numerical', 'Ratio');
    fprintf('%s\n', repmat('-', 1, 70));
    fprintf('%-25s %-15.3f %-15.3f %-10.2fx\n', 'Avg Solve Time (ms)', analytical_time, numerical_time, speedup_factor);
    fprintf('%-25s %-15.2e %-15.2e %-10.2f%%\n', 'Average Cost', analytical_cost, numerical_cost, cost_difference);
    fprintf('%-25s %-15.2e %-15.2e %-10.2e\n', 'Final State Norm', analytical_norm, numerical_norm, accuracy_difference);
    
    % Real-time capability
    analytical_freq = 1000 / analytical_time;
    numerical_freq = 1000 / numerical_time;
    
    fprintf('\n=== REAL-TIME PERFORMANCE ===\n');
    fprintf('Analytical derivatives: %.1f Hz\n', analytical_freq);
    fprintf('Numerical derivatives:  %.1f Hz\n', numerical_freq);
    
    % Control frequency classification
    fprintf('\nControl frequency capability:\n');
    if analytical_freq >= 100
        fprintf('  Analytical: High-frequency control (>100Hz) ✓\n');
    elseif analytical_freq >= 50
        fprintf('  Analytical: Medium-frequency control (50-100Hz)\n');
    else
        fprintf('  Analytical: Low-frequency control (<50Hz)\n');
    end
    
    if numerical_freq >= 100
        fprintf('  Numerical: High-frequency control (>100Hz) ✓\n');
    elseif numerical_freq >= 50
        fprintf('  Numerical: Medium-frequency control (50-100Hz)\n');
    else
        fprintf('  Numerical: Low-frequency control (<50Hz)\n');
    end
    
    % Recommendations
    fprintf('\n=== RECOMMENDATIONS ===\n');
    if speedup_factor > 10
        fprintf('• Analytical derivatives provide SIGNIFICANT speedup (%.1fx)\n', speedup_factor);
        fprintf('• Strongly recommended for real-time applications\n');
    elseif speedup_factor > 3
        fprintf('• Analytical derivatives provide substantial speedup (%.1fx)\n', speedup_factor);
        fprintf('• Recommended for performance-critical applications\n');
    else
        fprintf('• Moderate performance difference (%.1fx)\n', speedup_factor);
        fprintf('• Choice depends on implementation complexity vs performance needs\n');
    end
    
    if cost_difference < 1
        fprintf('• Solution quality is nearly identical (<1%% difference)\n');
    elseif cost_difference < 5
        fprintf('• Minor solution quality difference (%.1f%%)\n', cost_difference);
    else
        fprintf('• Notable solution quality difference (%.1f%%)\n', cost_difference);
    end
    
    if accuracy_difference < 1e-6
        fprintf('• Final accuracy is virtually identical\n');
    else
        fprintf('• Final accuracy difference: %.2e\n', accuracy_difference);
    end
end

fprintf('\n=== ANALYSIS COMPLETED ===\n');
fprintf('Generated plots:\n');
fprintf('  - analytical_vs_numerical_comparison.png (main comparison)\n');
if has_detailed_data
    fprintf('  - analytical_vs_numerical_detailed.png (detailed timing analysis)\n');
end
fprintf('===============================================\n');
