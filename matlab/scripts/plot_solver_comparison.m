%% Plot Simplified Solver Comparison Results
% Plots: Cost vs Iterations, Control Effort, and Computation Time

%% Clean Start
clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('SIP');


%% Load Data
fprintf('=== SOLVER COMPARISON ANALYSIS ===\n');

try
    % Load summary data
    summary_data = readtable(data_path('solver_comparison_summary.csv'));
    fprintf('Loaded summary data for %d solvers\n', height(summary_data));
    
    % Load cost vs iterations
    cost_data = readtable(data_path('solver_cost_vs_iter.csv'));
    fprintf('Loaded cost vs iterations data with %d points\n', height(cost_data));
    
    % Load trajectories (optional)
    try
        traj_data = readtable(data_path('solver_trajectories.csv'));
        fprintf('Loaded trajectory data with %d points\n', height(traj_data));
        has_traj_data = true;
    catch
        fprintf('No trajectory data found - skipping robot visualization\n');
        has_traj_data = false;
    end
    
catch ME
    error('Could not load data files. Please run solver_comparison.cpp first!\nError: %s', ME.message);
end

%% Data Processing
solvers = summary_data.solver_name;
num_solvers = length(solvers);
fprintf('Found %d solvers: %s\n', num_solvers, strjoin(solvers, ', '));

% Color scheme
colors = [
    0.8, 0.2, 0.2;  % Red - DDP
    0.2, 0.6, 0.8;  % Blue - FDDP  
    0.2, 0.8, 0.2;  % Green - BoxFDDP
    0.8, 0.6, 0.2;  % Orange - SQP
    0.6, 0.2, 0.8;  % Purple - CSQP
];

markers = {'o', 's', '^', 'd', 'v'};
line_styles = {'-', '--', '-.', ':', '-'};

%% Figure: Cost vs Iterations for All Solvers
fprintf('Creating cost vs iterations plot...\n');

figure('Position', [100, 100, 1400, 600]);

subplot(1, 2, 1);
hold on;
legend_entries = {};

for i = 1:num_solvers
    solver_name = solvers{i};
    solver_mask = strcmp(cost_data.solver_name, solver_name);
    
    if any(solver_mask)
        solver_cost_data = cost_data(solver_mask, :);
        iterations = solver_cost_data.iteration;
        costs = solver_cost_data.cost;
        
        % Only plot if we have cost data
        if ~isempty(costs) && any(~isnan(costs))
            semilogy(iterations, costs, 'LineWidth', 3, 'Color', colors(i, :), ...
                    'Marker', markers{i}, 'MarkerSize', 6, 'MarkerFaceColor', colors(i, :), ...
                    'LineStyle', line_styles{i});
            legend_entries{end+1} = solver_name;
        end
    end
end

xlabel('Iteration', 'FontSize', 12);
ylabel('Cost', 'FontSize', 12);
title('Cost Convergence Comparison', 'FontSize', 14, 'FontWeight', 'bold');
legend(legend_entries, 'Location', 'best', 'FontSize', 10);
grid on;
set(gca, 'FontSize', 11);
hold off;

% Subplot 2: Performance Metrics
subplot(1, 2, 2);

% Extract metrics
target_reached = summary_data.converged_to_target;
iterations = summary_data.iterations;
solve_times = summary_data.solve_time_ms;
state_norms = summary_data.final_state_norm;
control_efforts = summary_data.control_effort;

% Create grouped bar chart
metrics = [iterations, solve_times/1000, state_norms*100, control_efforts]; % Scale for visibility
bar_data = metrics';

bar_handle = bar(bar_data, 'grouped');
set(gca, 'XTickLabel', {'Iterations', 'Time (s)', 'State Norm (×100)', 'Control Effort'});
ylabel('Value', 'FontSize', 12);
title('Performance Metrics Comparison', 'FontSize', 14, 'FontWeight', 'bold');

% Color bars
for i = 1:num_solvers
    bar_handle(i).FaceColor = colors(i, :);
end

legend(solvers, 'Location', 'best', 'FontSize', 10);
grid on;
set(gca, 'FontSize', 11);

% Add text annotations for target reached
for i = 1:num_solvers
    if target_reached(i)
        text(4, control_efforts(i), '✓', 'HorizontalAlignment', 'center', ...
             'FontSize', 16, 'FontWeight', 'bold', 'Color', 'green');
    else
        text(4, control_efforts(i), '✗', 'HorizontalAlignment', 'center', ...
             'FontSize', 16, 'FontWeight', 'bold', 'Color', 'red');
    end
end

sgtitle('Solver Comparison for Soft Robot Control', 'FontSize', 16, 'FontWeight', 'bold');
saveas(gcf, results_path('plots','solver_comparison_results.png'));
fprintf('Saved: solver_comparison_results.png\n');

%% Individual Metrics Analysis
figure('Position', [200, 200, 1600, 1000]);

% Subplot 1: Iterations Required
subplot(2, 3, 1);
bar(iterations, 'FaceColor', 'flat', 'CData', colors(1:num_solvers, :));
set(gca, 'XTickLabel', solvers);
ylabel('Iterations');
title('Iterations to Convergence');
grid on;
set(gca, 'FontSize', 10);

% Subplot 2: Computation Time
subplot(2, 3, 2);
bar(solve_times, 'FaceColor', 'flat', 'CData', colors(1:num_solvers, :));
set(gca, 'XTickLabel', solvers);
ylabel('Time (ms)');
title('Computation Time');
grid on;
set(gca, 'FontSize', 10);

% Subplot 3: Final State Accuracy
subplot(2, 3, 3);
bar(state_norms, 'FaceColor', 'flat', 'CData', colors(1:num_solvers, :));
set(gca, 'XTickLabel', solvers);
ylabel('Final State Norm');
title('Target Accuracy');
grid on;
set(gca, 'YScale', 'log');
set(gca, 'FontSize', 10);

% Add target tolerance line
hold on;
yline(1e-2, 'r--', 'LineWidth', 2, 'Label', 'Target Tolerance');
hold off;

% Subplot 4: Control Effort
subplot(2, 3, 4);
bar(control_efforts, 'FaceColor', 'flat', 'CData', colors(1:num_solvers, :));
set(gca, 'XTickLabel', solvers);
ylabel('Integrated Control Effort');
title('Control Effort Comparison');
grid on;
set(gca, 'FontSize', 10);

% Subplot 5: Success Rate
subplot(2, 3, 5);
bar(target_reached, 'FaceColor', 'flat', 'CData', colors(1:num_solvers, :));
set(gca, 'XTickLabel', solvers);
ylabel('Target Reached (1=Yes, 0=No)');
title('Success Rate');
ylim([0, 1.2]);
grid on;
set(gca, 'FontSize', 10);

% Add text labels
for i = 1:num_solvers
    if target_reached(i)
        text(i, 1.05, 'SUCCESS', 'HorizontalAlignment', 'center', ...
             'FontWeight', 'bold', 'Color', 'green');
    else
        text(i, 0.05, 'FAILED', 'HorizontalAlignment', 'center', ...
             'FontWeight', 'bold', 'Color', 'red');
    end
end

% Subplot 6: Efficiency (Time vs Accuracy trade-off)
subplot(2, 3, 6);
successful_solvers = target_reached == 1;
if any(successful_solvers)
    successful_indices = find(successful_solvers);
    scatter_colors = colors(successful_indices, :);
    scatter(solve_times(successful_solvers), state_norms(successful_solvers), ...
           100, scatter_colors, 'filled');
    
    % Add solver labels
    successful_indices = find(successful_solvers);
    for j = 1:length(successful_indices)
        i = successful_indices(j);
        text(solve_times(i), state_norms(i), ['  ' solvers{i}], ...
             'FontSize', 10, 'FontWeight', 'bold');
    end
end

xlabel('Computation Time (ms)');
ylabel('Final State Norm');
title('Time vs Accuracy Trade-off');
set(gca, 'XScale', 'log', 'YScale', 'log');
grid on;
set(gca, 'FontSize', 10);

sgtitle('Detailed Solver Performance Analysis', 'FontSize', 16, 'FontWeight', 'bold');
saveas(gcf, results_path('plots','solver_detailed_metrics.png'));
fprintf('Saved: solver_detailed_metrics.png\n');

%% Performance Summary Table
fprintf('\n=== PERFORMANCE SUMMARY TABLE ===\n');
fprintf('%-10s %-8s %-8s %-12s %-12s %-15s\n', ...
        'Solver', 'Target', 'Iters', 'Time (ms)', 'State Norm', 'Control Effort');
fprintf('%s\n', repmat('-', 1, 70));

for i = 1:num_solvers
    fprintf('%-10s %-8s %-8d %-12.2f %-12.4e %-15.3f\n', ...
            solvers{i}, ...
            char("YES" * target_reached(i) + "NO" * ~target_reached(i)), ...
            iterations(i), ...
            solve_times(i), ...
            state_norms(i), ...
            control_efforts(i));
end

%% Find and Report Best Performers
successful_indices = find(target_reached);
if ~isempty(successful_indices)
    fprintf('\n=== BEST PERFORMERS (Target Reached) ===\n');
    
    % Best accuracy
    [~, best_acc_idx] = min(state_norms(successful_indices));
    best_accuracy_solver = successful_indices(best_acc_idx);
    fprintf('Best accuracy: %s (State norm: %.6f)\n', ...
            solvers{best_accuracy_solver}, state_norms(best_accuracy_solver));
    
    % Fastest
    [~, fastest_idx] = min(solve_times(successful_indices));
    fastest_solver = successful_indices(fastest_idx);
    fprintf('Fastest: %s (%.2f ms)\n', ...
            solvers{fastest_solver}, solve_times(fastest_solver));
    
    % Lowest control effort
    [~, efficient_idx] = min(control_efforts(successful_indices));
    efficient_solver = successful_indices(efficient_idx);
    fprintf('Most efficient: %s (Control effort: %.3f)\n', ...
            solvers{efficient_solver}, control_efforts(efficient_solver));
    
    % Fewest iterations
    [~, fewest_iter_idx] = min(iterations(successful_indices));
    fewest_iter_solver = successful_indices(fewest_iter_idx);
    fprintf('Fewest iterations: %s (%d iterations)\n', ...
            solvers{fewest_iter_solver}, iterations(fewest_iter_solver));
else
    fprintf('\nWarning: No solvers successfully reached the target!\n');
end

%% Robot Visualization for Successful Solvers
if has_traj_data
    fprintf('\n=== ROBOT VISUALIZATION ===\n');
    
    % Get successful solvers that have trajectory data
    successful_solvers_with_traj = unique(traj_data.solver_name);
    fprintf('Creating robot visualizations for %d successful solvers\n', length(successful_solvers_with_traj));
    
    % Set properties for robot visualization (matching other scripts)
    prop.E = 1e6;
    prop.analytical = 1;
    prop.L = 1;
    prop.B = @(X) [0 0 ; 1 X  ; zeros(4, 2)];
    prop.ndof = 2;
    prop.np = 10;
    prop.h = 0.01;
    prop.xi_star = [0;0;0;1;0;0];
    prop.g_X_init = eye(4);
    prop.g_X_init(:,1) = [0; 0; 1; 0];
    prop.g_X_init(:,3) = [-1; 0; 0; 0];
    prop.v = 0.5;
    prop.G = prop.E / (2*(1 + prop.v));
    prop.r = 0.03;
    Jy_prop = (pi/4)*prop.r^4;
    Jz_prop = Jy_prop; Jx_prop = Jy_prop + Jz_prop;
    A_prop = pi*prop.r^2;
    prop.M_bar = 1e3 * diag([Jx_prop, Jy_prop, Jz_prop, A_prop, A_prop, A_prop]);
    prop.Sigma = diag([prop.G*Jx_prop, prop.E*Jy_prop, prop.E*Jz_prop, ...
                       A_prop*prop.E, A_prop*prop.G, A_prop*prop.G]);
    prop.Upsilon = 1e4 * diag([Jx_prop, 3*Jy_prop, 3*Jz_prop, 3*A_prop, A_prop, A_prop]);
    
    for i = 1:length(successful_solvers_with_traj)
        solver_name = successful_solvers_with_traj{i};
        fprintf('Creating robot visualization for %s solver...\n', solver_name);
        
        % Extract trajectory for this solver
        solver_mask = strcmp(traj_data.solver_name, solver_name);
        solver_traj = traj_data(solver_mask, :);
        
        if height(solver_traj) > 0
            % Prepare data for plot_robot function
            X_sim = [solver_traj.q1, solver_traj.q2, solver_traj.q1_dot, solver_traj.q2_dot];
            time_sim = solver_traj.time_step;
            
            % Set solver-specific properties
            prop.title = sprintf("Solver Comparison - %s", solver_name);
            prop.video_filename = sprintf("solver_%s_robot", lower(solver_name));
            
            % Call plot_robot function
            try
                plot_robot(X_sim, prop, 1:length(time_sim));
                fprintf('  Robot visualization for %s completed successfully.\n', solver_name);
            catch ME
                fprintf('  Warning: plot_robot failed for %s: %s\n', solver_name, ME.message);
                
                % Alternative: Simple trajectory visualization
                fprintf('  Creating alternative trajectory plot for %s...\n', solver_name);
                
                figure('Position', [400 + i*50, 400 + i*50, 800, 600]);
                
                subplot(2,2,1);
                plot(time_sim, X_sim(:,1), 'LineWidth', 2);
                xlabel('Time (s)'); ylabel('q_1'); title(sprintf('%s: Joint 1', solver_name));
                grid on;
                
                subplot(2,2,2);
                plot(time_sim, X_sim(:,2), 'LineWidth', 2);
                xlabel('Time (s)'); ylabel('q_2'); title(sprintf('%s: Joint 2', solver_name));
                grid on;
                
                subplot(2,2,3);
                plot(time_sim, X_sim(:,3), 'LineWidth', 2);
                xlabel('Time (s)'); ylabel('q_1 dot'); title(sprintf('%s: Joint 1 Velocity', solver_name));
                grid on;
                
                subplot(2,2,4);
                plot(time_sim, X_sim(:,4), 'LineWidth', 2);
                xlabel('Time (s)'); ylabel('q_2 dot'); title(sprintf('%s: Joint 2 Velocity', solver_name));
                grid on;
                
                sgtitle(sprintf('%s Solver - State Trajectories', solver_name), 'FontSize', 14, 'FontWeight', 'bold');
                saveas(gcf, results_path('plots', sprintf('solver_%s_trajectories.png', lower(solver_name))));
                
                fprintf('  Saved alternative trajectory plot: solver_%s_trajectories.png\n', lower(solver_name));
            end
        end
    end
    
    % Comparison plot of all successful trajectories
    if length(successful_solvers_with_traj) > 1
        fprintf('Creating trajectory comparison plot...\n');
        
        figure('Position', [500, 500, 1400, 800]);
        
        subplot(2,2,1);
        hold on;
        legend_entries = {};
        for i = 1:length(successful_solvers_with_traj)
            solver_name = successful_solvers_with_traj{i};
            solver_mask = strcmp(traj_data.solver_name, solver_name);
            solver_traj = traj_data(solver_mask, :);
            
            if height(solver_traj) > 0
                % Find original solver index for consistent coloring
                orig_solver_idx = find(strcmp(solvers, solver_name));
                plot(solver_traj.time_step, solver_traj.q1, 'LineWidth', 2, 'Color', colors(orig_solver_idx, :));
                legend_entries{end+1} = solver_name;
            end
        end
        xlabel('Time (s)'); ylabel('q_1'); title('Joint 1 Comparison');
        legend(legend_entries, 'Location', 'best'); grid on;
        hold off;
        
        subplot(2,2,2);
        hold on;
        for i = 1:length(successful_solvers_with_traj)
            solver_name = successful_solvers_with_traj{i};
            solver_mask = strcmp(traj_data.solver_name, solver_name);
            solver_traj = traj_data(solver_mask, :);
            
            if height(solver_traj) > 0
                % Find original solver index for consistent coloring
                orig_solver_idx = find(strcmp(solvers, solver_name));
                plot(solver_traj.time_step, solver_traj.q2, 'LineWidth', 2, 'Color', colors(orig_solver_idx, :));
            end
        end
        xlabel('Time (s)'); ylabel('q_2'); title('Joint 2 Comparison');
        legend(legend_entries, 'Location', 'best'); grid on;
        hold off;
        
        subplot(2,2,3);
        hold on;
        for i = 1:length(successful_solvers_with_traj)
            solver_name = successful_solvers_with_traj{i};
            solver_mask = strcmp(traj_data.solver_name, solver_name);
            solver_traj = traj_data(solver_mask, :);
            
            if height(solver_traj) > 0
                % Find original solver index for consistent coloring
                orig_solver_idx = find(strcmp(solvers, solver_name));
                plot(solver_traj.time_step, solver_traj.u1, 'LineWidth', 2, 'Color', colors(orig_solver_idx, :));
            end
        end
        xlabel('Time (s)'); ylabel('u_1'); title('Control Input Comparison');
        legend(legend_entries, 'Location', 'best'); grid on;
        hold off;
        
        subplot(2,2,4);
        hold on;
        for i = 1:length(successful_solvers_with_traj)
            solver_name = successful_solvers_with_traj{i};
            solver_mask = strcmp(traj_data.solver_name, solver_name);
            solver_traj = traj_data(solver_mask, :);
            
            if height(solver_traj) > 0
                % Find original solver index for consistent coloring
                orig_solver_idx = find(strcmp(solvers, solver_name));
                state_norm = sqrt(solver_traj.q1.^2 + solver_traj.q2.^2 + solver_traj.q1_dot.^2 + solver_traj.q2_dot.^2);
                plot(solver_traj.time_step, state_norm, 'LineWidth', 2, 'Color', colors(orig_solver_idx, :));
            end
        end
        xlabel('Time (s)'); ylabel('||x||'); title('State Norm Evolution');
        legend(legend_entries, 'Location', 'best'); grid on;
        yline(1e-2, 'r--', 'LineWidth', 1, 'Label', 'Target Tolerance');
        hold off;
        
        sgtitle('Trajectory Comparison - All Successful Solvers', 'FontSize', 16, 'FontWeight', 'bold');
        saveas(gcf, results_path('plots','solver_trajectory_comparison.png'));
        fprintf('Saved trajectory comparison: solver_trajectory_comparison.png\n');
    end
    
    fprintf('Robot visualization completed.\n');
end

fprintf('\n=== SOLVER COMPARISON ANALYSIS COMPLETED ===\n');
fprintf('Generated plots:\n');
fprintf('  - solver_comparison_results.png (main comparison)\n');
fprintf('  - solver_detailed_metrics.png (detailed analysis)\n');
if has_traj_data
    fprintf('  - solver_trajectory_comparison.png (trajectory comparison)\n');
    fprintf('  - solver_*_robot.* (robot animations via plot_robot)\n');
    fprintf('  - solver_*_trajectories.png (fallback trajectory plots)\n');
end
fprintf('=========================================\n');
