%% Plot NDOF vs Computation Time Analysis Results
% Analyzes computational complexity scaling with degrees of freedom

clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths;


fprintf('=== NDOF COMPUTATION TIME ANALYSIS ===\n');

%% Load Data
try
    % Load summary data
    summary_data = readtable(data_path('ndof_computation_time_summary.csv'));
    fprintf('Loaded summary data for %d NDOF cases\n', height(summary_data));
    
    % Load detailed timing data (optional for statistical analysis)
    try
        detailed_data = readtable(data_path('ndof_solve_times_detailed.csv'));
        fprintf('Loaded detailed timing data with %d data points\n', height(detailed_data));
        has_detailed_data = true;
    catch
        fprintf('No detailed timing data found - using summary only\n');
        has_detailed_data = false;
    end
    
catch ME
    error('Could not load data files. Please run ndof_computation_time.cpp first!\nError: %s', ME.message);
end

%% Data Processing
ndof_values = summary_data.ndof;
num_cases = length(ndof_values);
fprintf('NDOF cases analyzed: %s\n', mat2str(ndof_values'));

% Extract key metrics
avg_solve_times = summary_data.avg_solve_time_ms;
total_sim_times = summary_data.total_simulation_time_ms;
avg_costs = summary_data.avg_cost;
final_norms = summary_data.final_state_norm;
converged = logical(summary_data.converged);

% Color scheme for different NDOF values
colors = [
    0.2, 0.6, 0.8;  % Light blue - NDOF=1
    0.8, 0.4, 0.2;  % Orange - NDOF=2
    0.4, 0.8, 0.4;  % Green - NDOF=3
    0.8, 0.2, 0.6;  % Pink - NDOF=4
    0.6, 0.4, 0.8;  % Purple - NDOF=5
];

%% Main Analysis Figure
figure('Position', [100, 100, 1600, 1200]);

% Subplot 1: Average Solve Time vs NDOF
successful_cases = converged;
if any(successful_cases)
    loglog(ndof_values(successful_cases), avg_solve_times(successful_cases), 'o-', 'LineWidth', 3, 'MarkerSize', 8);
    
    % Fit polynomial to understand scaling
    if sum(successful_cases) >= 3
        log_ndof = log(ndof_values(successful_cases));
        log_times = log(avg_solve_times(successful_cases));
        p = polyfit(log_ndof, log_times, 1);
        
        % Generate fit line
        ndof_fit = linspace(min(ndof_values), max(ndof_values), 100);
        time_fit = exp(p(2)) * (ndof_fit .^ p(1));
        
        hold on;
        loglog(ndof_fit, time_fit, '--r', 'LineWidth', 2);
        
        % Add scaling annotation
        % text(0.05, 0.95, sprintf('Scaling: O(n^{%.2f})', p(1)), 'Units', 'normalized', ...
             % 'FontSize', 12, 'FontWeight', 'bold', 'BackgroundColor', 'white');
        
        hold off;
    end
end

xlabel('NDOF');
ylabel('Average Solve Time (ms)');
title('Computational Complexity vs NDOF');
grid on;
set(gca, 'FontSize', 21);
%% 
% Subplot 2: Total Simulation Time vs NDOF
figure;
subplot(2, 3, 2);
if any(successful_cases)
    semilogy(ndof_values(successful_cases), total_sim_times(successful_cases), 's-', 'LineWidth', 3, 'MarkerSize', 8, 'Color', [0.8, 0.4, 0.2]);
end
xlabel('NDOF');
ylabel('Total Simulation Time (ms)');
title('Total NMPC Simulation Time');
grid on;
set(gca, 'FontSize', 11);

% Subplot 3: Performance vs Accuracy Trade-off
subplot(2, 3, 3);
if any(successful_cases)
    scatter(avg_solve_times(successful_cases), final_norms(successful_cases), 100, ndof_values(successful_cases), 'filled');
    colorbar;
    cbar = colorbar;
    cbar.Label.String = 'NDOF';
    
    % Add NDOF labels
    for i = 1:num_cases
        if successful_cases(i)
            text(avg_solve_times(i), final_norms(i), sprintf('  %d', ndof_values(i)), ...
                 'FontSize', 10, 'FontWeight', 'bold');
        end
    end
end

xlabel('Average Solve Time (ms)');
ylabel('Final State Norm');
title('Speed vs Accuracy Trade-off');
set(gca, 'YScale', 'log');
grid on;
set(gca, 'FontSize', 11);

% Subplot 4: Computational Efficiency
subplot(2, 3, 4);
efficiency = 1 ./ (avg_solve_times .* ndof_values);  % Inverse of time*complexity
if any(successful_cases)
    bar(ndof_values(successful_cases), efficiency(successful_cases), 'FaceColor', 'flat', 'CData', colors(successful_cases, :));
end
xlabel('NDOF');
ylabel('Efficiency (1/(ms·NDOF))');
title('Computational Efficiency');
grid on;
set(gca, 'FontSize', 11);

% Subplot 5: Cost Evolution Comparison (if detailed data available)
subplot(2, 3, 5);
if has_detailed_data
    hold on;
    legend_entries = {};
    
    unique_ndofs = unique(detailed_data.ndof);
    for i = 1:length(unique_ndofs)
        ndof_val = unique_ndofs(i);
        mask = detailed_data.ndof == ndof_val;
        
        if any(mask)
            ndof_data = detailed_data(mask, :);
            iterations = ndof_data.iteration;
            costs = ndof_data.cost;
            
            % Plot cost evolution (subsample for clarity)
            step_size = max(1, floor(length(iterations)/200));
            plot_indices = 1:step_size:length(iterations);
            
            color_idx = find(ndof_values == ndof_val);
            if ~isempty(color_idx) && color_idx <= size(colors, 1)
                semilogy(iterations(plot_indices), costs(plot_indices), 'LineWidth', 2, 'Color', colors(color_idx, :));
                legend_entries{end+1} = sprintf('NDOF=%d', ndof_val);
            end
        end
    end
    
    xlabel('NMPC Iteration');
    ylabel('Cost');
    title('Cost Evolution During NMPC');
    legend(legend_entries, 'Location', 'best');
    grid on;
    hold off;
else
    % Alternative: show average costs
    if any(successful_cases)
        bar(ndof_values(successful_cases), avg_costs(successful_cases), 'FaceColor', 'flat', 'CData', colors(successful_cases, :));
    end
    xlabel('NDOF');
    ylabel('Average Cost');
    title('Average Cost by NDOF');
    grid on;
    set(gca, 'YScale', 'log');
end
set(gca, 'FontSize', 11);

% Subplot 6: Success Rate and Convergence
subplot(2, 3, 6);
success_rate = double(converged) * 100;
bar_colors = repmat([0.2, 0.8, 0.2], sum(converged), 1);  % Green for success
if any(~converged)
    bar_colors = [bar_colors; repmat([0.8, 0.2, 0.2], sum(~converged), 1)];  % Red for failure
end

bar(ndof_values, success_rate, 'FaceColor', 'flat', 'CData', colors);

% Add success/failure labels
for i = 1:num_cases
    if converged(i)
        text(ndof_values(i), 50, 'SUCCESS', 'HorizontalAlignment', 'center', ...
             'FontWeight', 'bold', 'Color', 'green', 'FontSize', 10);
    else
        text(ndof_values(i), 50, 'FAILED', 'HorizontalAlignment', 'center', ...
             'FontWeight', 'bold', 'Color', 'red', 'FontSize', 10);
    end
end

xlabel('NDOF');
ylabel('Success Rate (%)');
title('NMPC Convergence Success');
ylim([0, 120]);
grid on;
set(gca, 'FontSize', 11);

sgtitle('NDOF vs Computation Time Analysis', 'FontSize', 16, 'FontWeight', 'bold');
saveas(gcf, results_path('plots','ndof_computation_analysis.png'));
fprintf('Saved: ndof_computation_analysis.png\n');

%% Detailed Statistical Analysis (if detailed data available)
if has_detailed_data
    fprintf('\n=== DETAILED STATISTICAL ANALYSIS ===\n');
    
    figure('Position', [200, 200, 1400, 1000]);
    
    unique_ndofs = unique(detailed_data.ndof);
    num_subplots = length(unique_ndofs);
    
    for i = 1:num_subplots
        ndof_val = unique_ndofs(i);
        mask = detailed_data.ndof == ndof_val;
        
        if any(mask)
            ndof_data = detailed_data(mask, :);
            solve_times = ndof_data.solve_time_ms;
            
            subplot(2, ceil(num_subplots/2), i);
            
            % Histogram of solve times
            histogram(solve_times, 30, 'Normalization', 'probability', 'FaceAlpha', 0.7);
            
            % Add statistics
            mean_time = mean(solve_times);
            std_time = std(solve_times);
            median_time = median(solve_times);
            
            xline(mean_time, 'r-', 'LineWidth', 2, 'Label', sprintf('Mean: %.2f ms', mean_time));
            xline(median_time, 'g--', 'LineWidth', 2, 'Label', sprintf('Median: %.2f ms', median_time));
            
            xlabel('Solve Time (ms)');
            ylabel('Probability');
            title(sprintf('NDOF=%d: Solve Time Distribution', ndof_val));
            legend('Location', 'best');
            grid on;
            
            % Print statistics
            fprintf('NDOF=%d: Mean=%.3f ms, Std=%.3f ms, Median=%.3f ms\n', ...
                   ndof_val, mean_time, std_time, median_time);
        end
    end
    
    sgtitle('Solve Time Distribution Analysis', 'FontSize', 16, 'FontWeight', 'bold');
    saveas(gcf, results_path('plots','ndof_timing_distributions.png'));
    fprintf('Saved: ndof_timing_distributions.png\n');
end

%% Scaling Analysis and Extrapolation
figure('Position', [300, 300, 1000, 800]);

% Theoretical complexity curves
ndof_theory = 1:10;
complexity_linear = ndof_theory;           % O(n)
complexity_quadratic = ndof_theory.^2;     % O(n²)
complexity_cubic = ndof_theory.^3;         % O(n³)

subplot(2, 2, 1);
if any(successful_cases)
    loglog(ndof_values(successful_cases), avg_solve_times(successful_cases), 'o-', 'LineWidth', 3, 'MarkerSize', 8, 'DisplayName', 'Measured');
    
    hold on;
    % Normalize theoretical curves to match data
    if sum(successful_cases) >= 2
        scale_factor = avg_solve_times(find(successful_cases, 1)) / complexity_cubic(ndof_values(find(successful_cases, 1)));
        
        loglog(ndof_theory, scale_factor * complexity_linear, '--', 'LineWidth', 2, 'DisplayName', 'O(n)');
        loglog(ndof_theory, scale_factor * complexity_quadratic, '-.', 'LineWidth', 2, 'DisplayName', 'O(n²)');
        loglog(ndof_theory, scale_factor * complexity_cubic, ':', 'LineWidth', 2, 'DisplayName', 'O(n³)');
    end
    hold off;
    
    xlabel('NDOF');
    ylabel('Solve Time (ms)');
    title('Computational Scaling Comparison');
    legend('Location', 'best');
    grid on;
end

% Memory scaling estimate (subplot 2)
subplot(2, 2, 2);
if any(successful_cases)
    % Estimate memory usage: state dimension scales as 2*ndof, 
    % Hessian scales as (2*ndof)², etc.
    estimated_memory = (2 * ndof_values).^2;  % Approximate Hessian storage
    
    loglog(ndof_values(successful_cases), estimated_memory(successful_cases), 's-', 'LineWidth', 3, 'MarkerSize', 8);
    xlabel('NDOF');
    ylabel('Estimated Memory (elements)');
    title('Memory Scaling Estimate');
    grid on;
end

% Efficiency vs NDOF (subplot 3)
subplot(2, 2, 3);
if any(successful_cases)
    throughput = 1000 ./ avg_solve_times;  % Iterations per second
    plot(ndof_values(successful_cases), throughput(successful_cases), 'd-', 'LineWidth', 3, 'MarkerSize', 8);
    xlabel('NDOF');
    ylabel('Throughput (iter/s)');
    title('NMPC Throughput');
    grid on;
end

% Cost vs Computation Trade-off (subplot 4)
subplot(2, 2, 4);
if any(successful_cases)
    normalized_cost = avg_costs(successful_cases) / min(avg_costs(successful_cases));
    normalized_time = avg_solve_times(successful_cases) / min(avg_solve_times(successful_cases));
    
    scatter(normalized_time, normalized_cost, 100, ndof_values(successful_cases), 'filled');
    colorbar;
    cbar = colorbar;
    cbar.Label.String = 'NDOF';
    
    xlabel('Normalized Solve Time');
    ylabel('Normalized Cost');
    title('Cost vs Time Trade-off');
    grid on;
end

sgtitle('Computational Scaling Analysis', 'FontSize', 16, 'FontWeight', 'bold');
saveas(gcf, results_path('plots','ndof_scaling_analysis.png'));
fprintf('Saved: ndof_scaling_analysis.png\n');

%% Summary Report
fprintf('\n=== COMPUTATIONAL PERFORMANCE SUMMARY ===\n');
fprintf('%-6s %-15s %-15s %-12s %-15s %-10s\n', ...
        'NDOF', 'Avg Solve (ms)', 'Total Sim (s)', 'Speedup', 'Final Norm', 'Success');
fprintf('%s\n', repmat('-', 1, 85));

baseline_time = min(avg_solve_times(successful_cases));
for i = 1:num_cases
    speedup_factor = baseline_time / avg_solve_times(i);
    
    fprintf('%-6d %-15.3f %-15.2f %-12.2fx %-15.2e %-10s\n', ...
            ndof_values(i), ...
            avg_solve_times(i), ...
            total_sim_times(i) / 1000, ...
            speedup_factor, ...
            final_norms(i), ...
            iif(converged(i), 'YES', 'NO'));
end

%% Find Optimal NDOF
if any(successful_cases)
    fprintf('\n=== PERFORMANCE RANKING ===\n');
    
    % Fastest solver
    [~, fastest_idx] = min(avg_solve_times(successful_cases));
    fastest_ndof = ndof_values(find(successful_cases, fastest_idx));
    fprintf('Fastest: NDOF=%d (%.3f ms average)\n', fastest_ndof(fastest_idx), min(avg_solve_times(successful_cases)));
    
    % Most accurate
    [~, accurate_idx] = min(final_norms(successful_cases));
    accurate_ndof = ndof_values(find(successful_cases, accurate_idx));
    fprintf('Most accurate: NDOF=%d (norm: %.2e)\n', accurate_ndof(accurate_idx), min(final_norms(successful_cases)));
    
    % Best efficiency (time per DOF)
    efficiency_metric = avg_solve_times ./ ndof_values;
    [~, efficient_idx] = min(efficiency_metric(successful_cases));
    efficient_ndof = ndof_values(find(successful_cases, efficient_idx));
    fprintf('Most efficient: NDOF=%d (%.3f ms/DOF)\n', efficient_ndof(efficient_idx), min(efficiency_metric(successful_cases)));
end

fprintf('\n=== ANALYSIS COMPLETED ===\n');
fprintf('Generated plots:\n');
fprintf('  - ndof_computation_analysis.png (main analysis)\n');
if has_detailed_data
    fprintf('  - ndof_timing_distributions.png (statistical analysis)\n');
end
fprintf('  - ndof_scaling_analysis.png (complexity analysis)\n');
fprintf('===========================================\n');

%% Helper function for conditional assignment
function result = iif(condition, true_val, false_val)
    if condition
        result = true_val;
    else
        result = false_val;
    end
end
