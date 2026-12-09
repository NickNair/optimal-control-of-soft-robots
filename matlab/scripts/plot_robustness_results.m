%% Plot Model Robustness Results
% Script to analyze and visualize robustness to model parameter mismatch

%% Clean Start
clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('SIP');


% Add paths (adjust as needed for your setup)

%% === Load Test Case Information ===
fprintf('=== MODEL ROBUSTNESS ANALYSIS ===\n');

% Load equilibrium data to get case information
try
    eq_data = readmatrix(data_path('equilibrium_positions.csv'));
    fprintf('Loaded equilibrium position data\n');
catch
    try
        eq_data = readmatrix(data_path('equilibrium_positions.csv'));
        fprintf('Loaded equilibrium position data\n');
    catch
        error('Could not find equilibrium_positions.csv. Please run calculate_equilibrium_positions.m first.');
    end
end

% Parse equilibrium data
num_cases = size(eq_data, 1);
case_info = struct();

% Read headers from CSV
try
    eq_table = readtable(data_path('equilibrium_positions.csv'));
catch
    eq_table = readtable(data_path('equilibrium_positions.csv'));
end

case_info.case_id = eq_table.case_id;
case_info.case_name = eq_table.case_name;
case_info.description = eq_table.description;
case_info.param_type = eq_table.param_type;
case_info.error_level = eq_table.error_level;
case_info.q_eq_target = [eq_table.q1_eq, eq_table.q2_eq];

fprintf('Found %d robustness test cases\n', num_cases);

%% === Load All Robustness Data ===
all_data = cell(num_cases, 1);
valid_cases = [];

for i = 1:num_cases
    filename = data_path(sprintf('robustness_case_%d_%s.csv', ...
                      case_info.case_id(i), case_info.case_name{i}));
    
    if exist(filename, 'file')
        try
            data = readmatrix(filename);
            all_data{i} = data;
            valid_cases = [valid_cases, i];
            fprintf('Loaded case %d: %s (%d samples)\n', i, case_info.description{i}, size(data,1));
        catch ME
            fprintf('Warning: Could not load case %d: %s\n', i, ME.message);
        end
    else
        % Try alternative path
        filename_alt = data_path(sprintf('robustness_case_%d_%s.csv', ...
                              case_info.case_id(i), case_info.case_name{i}));
        if exist(filename_alt, 'file')
            try
                data = readmatrix(filename_alt);
                all_data{i} = data;
                valid_cases = [valid_cases, i];
                fprintf('Loaded case %d: %s (%d samples)\n', i, case_info.description{i}, size(data,1));
            catch ME
                fprintf('Warning: Could not load case %d: %s\n', i, ME.message);
            end
        else
            fprintf('Warning: Could not find file for case %d\n', i);
        end
    end
end

if isempty(valid_cases)
    error('No valid robustness test data found. Please run model_robustness executable first.');
end

fprintf('Successfully loaded %d cases\n', length(valid_cases));

%% === Setup Model Properties ===
prop.L = 1;
prop.B = @(X) [0 0 ; 1 X  ; zeros(4, 2)];
prop.ndof = 2;
prop.np = 10;
prop.h = 0.01;
prop.xi_star = [0;0;0;1;0;0];

prop.g_X_init = eye(4);
prop.g_X_init(:,1) = [0; 0; 1; 0];
prop.g_X_init(:,3) = [-1; 0; 0; 0];

prop.E = 1e6;
prop.v = 0.5;
prop.G = prop.E / (2*(1 + prop.v));

prop.r = 0.03;
Jy = (pi/4)*prop.r^4;
Jz = Jy; Jx = Jy + Jz;
A = pi*prop.r^2;
prop.M_bar = 1e3 * diag([Jx, Jy, Jz, A, A, A]);

try
    prop.K = computeK(prop);
    prop.D = computeD(prop);
catch
    fprintf('Warning: Could not compute K and D matrices\n');
end

prop.G_bar = [0; 0; 0; 0; 0; -9.81];
prop.dt = 0.01;

%% === Create Individual Plots for Each Case ===
fprintf('\nGenerating individual robustness plots...\n');

plots_dir = results_path('plots', 'individual_robustness_plots');
if ~exist(plots_dir, 'dir')
    mkdir(plots_dir);
end

% Initialize summary statistics
summary_stats = zeros(length(valid_cases), 5);  % final_error, max_error, settling_time, max_control, rms_control
case_descriptions = cell(length(valid_cases), 1);

for case_num = 1:length(valid_cases)
    case_idx = valid_cases(case_num);
    data = all_data{case_idx};
    
    fprintf('Generating plots for Case %d: %s\n', case_idx, case_info.description{case_idx});
    
    % Extract data (from CSV headers: time,q1,q2,q1_dot,q2_dot,position_error_norm,velocity_error_norm,u1,control_effort,total_cost,running_cost,terminal_cost,parameter_mismatch_percent)
    time = data(:, 1);
    q1 = data(:, 2);
    q2 = data(:, 3);
    q1_dot = data(:, 4);
    q2_dot = data(:, 5);
    pos_error_norm = data(:, 6);
    vel_error_norm = data(:, 7);
    u1 = data(:, 8);
    control_effort = data(:, 9);
    total_cost = data(:, 10);
    running_cost = data(:, 11);
    terminal_cost = data(:, 12);
    param_mismatch = data(:, 13);
    
    % Target is zero (regulation to origin)
    q1_target = 0;
    q2_target = 0;
    
    % Create individual figure
    fig = figure('Position', [100 + 30*case_num, 100 + 20*case_num, 1400, 1000]);
    fig.Name = sprintf('Robustness Case %d: %s', case_idx, case_info.description{case_idx});
    
    % States plot with target (zero regulation)
    subplot(2,3,1);
    plot(time, q1, 'b', 'LineWidth', 2.5); hold on;
    plot(time, q2, 'r', 'LineWidth', 2.5);
    plot(time, zeros(size(time)), 'k--', 'LineWidth', 2);
    
    xlabel('Time (s)', 'FontSize', 12);
    ylabel('Modal Coordinates', 'FontSize', 12);
    title('State Evolution', 'FontSize', 14);
    legend('q_1', 'q_2', 'Target (zero)', 'Location', 'best');
    grid on; set(gca,'FontSize',11);
    
    % Control plot
    subplot(2,3,2);
    plot(time, u1, 'g', 'LineWidth', 2.5);
    xlabel('Time (s)', 'FontSize', 12);
    ylabel('Control Input u(t)', 'FontSize', 12);
    title('Control Response', 'FontSize', 14);
    grid on; set(gca,'FontSize',11);
    
    % Error evolution plot
    subplot(2,3,3);
    semilogy(time, pos_error_norm, 'b', 'LineWidth', 2.5); hold on;
    semilogy(time, vel_error_norm, 'r', 'LineWidth', 2.5);
    
    xlabel('Time (s)', 'FontSize', 12);
    ylabel('Error Norm (log scale)', 'FontSize', 12);
    title('Error Evolution', 'FontSize', 14);
    legend('Position Error', 'Velocity Error', 'Location', 'best');
    grid on; set(gca,'FontSize',11);
    
    % Cost evolution
    subplot(2,3,4);
    plot(time, total_cost, 'color', [0.5 0 0.8], 'LineWidth', 2.5);
    xlabel('Time (s)', 'FontSize', 12);
    ylabel('Total Cost', 'FontSize', 12);
    title('Cost Evolution', 'FontSize', 14);
    grid on; set(gca,'FontSize',11);
    
    % Phase portrait
    subplot(2,3,5);
    plot(q1, q2, 'b', 'LineWidth', 2); hold on;
    plot(q1(1), q2(1), 'go', 'MarkerSize', 10, 'MarkerFaceColor', 'g');
    plot(q1(end), q2(end), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
    plot(0, 0, 'kx', 'MarkerSize', 12, 'LineWidth', 3);
    
    xlabel('q_1', 'FontSize', 12);
    ylabel('q_2', 'FontSize', 12);
    title('Phase Portrait', 'FontSize', 14);
    legend('Trajectory', 'Start', 'End', 'Target (origin)', 'Location', 'best');
    grid on; set(gca,'FontSize',11);
    axis equal;
    
    % Performance metrics
    subplot(2,3,6);
    metrics_time = time(1:min(length(time), 500));  % Subsample for clarity
    metrics_idx = 1:min(length(time), 500);
    
    yyaxis left
    semilogy(metrics_time, pos_error_norm(metrics_idx), 'b', 'LineWidth', 2.5);
    ylabel('Position Error (log)', 'Color', 'b', 'FontSize', 12);
    
    yyaxis right
    plot(metrics_time, abs(u1(metrics_idx)), 'r', 'LineWidth', 2);
    ylabel('|Control Input|', 'Color', 'r', 'FontSize', 12);
    
    xlabel('Time (s)', 'FontSize', 12);
    title('Performance vs Control Effort', 'FontSize', 14);
    grid on; set(gca,'FontSize',11);
    
    % Add case information as title
    mismatch_str = '';
    if case_info.error_level(case_idx) > 0
        mismatch_str = sprintf(' (%.0f%% mismatch)', case_info.error_level(case_idx) * 100);
    end
    
    sgtitle({sprintf('Model Robustness Case %d: %s%s', case_idx, case_info.description{case_idx}, mismatch_str); ...
            sprintf('Target: Origin [0, 0], Parameter: %s', case_info.param_type{case_idx})}, ...
            'FontSize', 16, 'FontWeight', 'bold');
    
    % Save individual plot
    plot_filename = results_path('plots', 'individual_robustness_plots', ...
        sprintf('robustness_case_%d_%s.png', case_idx, case_info.case_name{case_idx}));
    saveas(gcf, plot_filename);
    
    % Calculate summary statistics
    case_descriptions{case_num} = case_info.description{case_idx};
    summary_stats(case_num, 1) = pos_error_norm(end);          % Final error
    summary_stats(case_num, 2) = max(pos_error_norm);          % Max error
    summary_stats(case_num, 3) = max(abs(u1));                 % Max control
    summary_stats(case_num, 4) = sqrt(mean(u1.^2));            % RMS control
    
    % Settling time (error < 5% of initial error)
    settling_threshold = 0.05 * pos_error_norm(1);
    settling_idx = find(pos_error_norm < settling_threshold, 1);
    if ~isempty(settling_idx)
        summary_stats(case_num, 5) = time(settling_idx);
    else
        summary_stats(case_num, 5) = NaN;
    end
    
    % Create robot animation if possible
    try
        X_sim = [q1, q2, q1_dot, q2_dot];
        prop.title = sprintf("Robustness Case %d: %s", case_idx, case_info.description{case_idx});
        prop.video_filename = sprintf("robustness_case_%d_%s", case_idx, case_info.case_name{case_idx});
        % plot_robot(X_sim, prop, 1:length(time));
        fprintf('  Robot animation created successfully\n');
    catch ME
        fprintf('  Warning: Robot animation failed: %s\n', ME.message);
    end
end

%% === Comparative Analysis Plots ===
fprintf('\nGenerating improved comparative analysis plots...\n');

% Group cases by parameter type
param_types = unique(case_info.param_type(valid_cases));
param_groups = struct();

for i = 1:length(param_types)
    param_type = param_types{i};
    param_groups.(param_type) = find(strcmp(case_info.param_type(valid_cases), param_type));
end

% Define consistent colors and markers for better visualization
mass_color = [0.2, 0.4, 0.8];      % Blue
stiffness_color = [0.8, 0.2, 0.2]; % Red
line_width = 3;
marker_size = 8;

%% === FIGURE 1: Main Performance Metrics ===
figure('Position', [50, 50, 1600, 1000]);

% % Plot 1: Final Error vs Parameter Mismatch
% subplot(2,3,1);
mass_inc_idx = param_groups.mass_increase;
mass_dec_idx = param_groups.mass_decrease;
stiff_inc_idx = param_groups.stiffness_increase;
stiff_dec_idx = param_groups.stiffness_decrease;
% 
% % Mass variations
% if ~isempty(mass_inc_idx)
%     error_levels = case_info.error_level(valid_cases(mass_inc_idx)) * 100;
%     final_errors = summary_stats(mass_inc_idx, 1);
%     semilogy(error_levels, final_errors, 'o-', 'Color', mass_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', mass_color); hold on;
% end
% if ~isempty(mass_dec_idx)
%     error_levels = case_info.error_level(valid_cases(mass_dec_idx)) * 100;
%     final_errors = summary_stats(mass_dec_idx, 1);
%     semilogy(error_levels, final_errors, 's--', 'Color', mass_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', mass_color); hold on;
% end
% 
% % Stiffness variations
% if ~isempty(stiff_inc_idx)
%     error_levels = case_info.error_level(valid_cases(stiff_inc_idx)) * 100;
%     final_errors = summary_stats(stiff_inc_idx, 1);
%     semilogy(error_levels, final_errors, '^-', 'Color', stiffness_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', stiffness_color); hold on;
% end
% if ~isempty(stiff_dec_idx)
%     error_levels = case_info.error_level(valid_cases(stiff_dec_idx)) * 100;
%     final_errors = summary_stats(stiff_dec_idx, 1);
%     semilogy(error_levels, final_errors, 'v--', 'Color', stiffness_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', stiffness_color); hold on;
% end
% 
% xlabel('Parameter Mismatch (%)', 'FontSize', 14);
% ylabel('Final Position Error (log scale)', 'FontSize', 14);
% title('Final Error vs Parameter Mismatch', 'FontSize', 16, 'FontWeight', 'bold');
% legend('Mass +', 'Mass -', 'Stiffness +', 'Stiffness -', 'Location', 'best', 'FontSize', 12);
% grid on; set(gca,'FontSize',13);
% 
% % Plot 2: Maximum Error vs Parameter Mismatch
% subplot(2,3,2);
% if ~isempty(mass_inc_idx)
%     error_levels = case_info.error_level(valid_cases(mass_inc_idx)) * 100;
%     max_errors = summary_stats(mass_inc_idx, 2);
%     semilogy(error_levels, max_errors, 'o-', 'Color', mass_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', mass_color); hold on;
% end
% if ~isempty(mass_dec_idx)
%     error_levels = case_info.error_level(valid_cases(mass_dec_idx)) * 100;
%     max_errors = summary_stats(mass_dec_idx, 2);
%     semilogy(error_levels, max_errors, 's--', 'Color', mass_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', mass_color); hold on;
% end
% if ~isempty(stiff_inc_idx)
%     error_levels = case_info.error_level(valid_cases(stiff_inc_idx)) * 100;
%     max_errors = summary_stats(stiff_inc_idx, 2);
%     semilogy(error_levels, max_errors, '^-', 'Color', stiffness_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', stiffness_color); hold on;
% end
% if ~isempty(stiff_dec_idx)
%     error_levels = case_info.error_level(valid_cases(stiff_dec_idx)) * 100;
%     max_errors = summary_stats(stiff_dec_idx, 2);
%     semilogy(error_levels, max_errors, 'v--', 'Color', stiffness_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', stiffness_color); hold on;
% end
% 
% xlabel('Parameter Mismatch (%)', 'FontSize', 14);
% ylabel('Maximum Position Error (log scale)', 'FontSize', 14);
% title('Maximum Error vs Parameter Mismatch', 'FontSize', 16, 'FontWeight', 'bold');
% legend('Mass +', 'Mass -', 'Stiffness +', 'Stiffness -', 'Location', 'best', 'FontSize', 12);
% grid on; set(gca,'FontSize',13);
% 
% % Plot 3: Control Effort vs Parameter Mismatch (REQUESTED PLOT)
% subplot(2,3,3);
% if ~isempty(mass_inc_idx)
%     error_levels = case_info.error_level(valid_cases(mass_inc_idx)) * 100;
%     max_controls = summary_stats(mass_inc_idx, 3);
%     plot(error_levels, max_controls, 'o-', 'Color', mass_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', mass_color); hold on;
% end
% if ~isempty(mass_dec_idx)
%     error_levels = case_info.error_level(valid_cases(mass_dec_idx)) * 100;
%     max_controls = summary_stats(mass_dec_idx, 3);
%     plot(error_levels, max_controls, 's--', 'Color', mass_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', mass_color); hold on;
% end
% if ~isempty(stiff_inc_idx)
%     error_levels = case_info.error_level(valid_cases(stiff_inc_idx)) * 100;
%     max_controls = summary_stats(stiff_inc_idx, 3);
%     plot(error_levels, max_controls, '^-', 'Color', stiffness_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', stiffness_color); hold on;
% end
% if ~isempty(stiff_dec_idx)
%     error_levels = case_info.error_level(valid_cases(stiff_dec_idx)) * 100;
%     max_controls = summary_stats(stiff_dec_idx, 3);
%     plot(error_levels, max_controls, 'v--', 'Color', stiffness_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', stiffness_color); hold on;
% end
% 
% xlabel('Parameter Mismatch (%)', 'FontSize', 14);
% ylabel('Maximum |Control Input|', 'FontSize', 14);
% title('Control Effort vs Parameter Mismatch', 'FontSize', 16, 'FontWeight', 'bold');
% legend('Mass +', 'Mass -', 'Stiffness +', 'Stiffness -', 'Location', 'best', 'FontSize', 12);
% grid on; set(gca,'FontSize',13);

% Plot 4: RMS Control Effort vs Parameter Mismatch
subplot(1,2,1);
if ~isempty(mass_inc_idx)
    error_levels = case_info.error_level(valid_cases(mass_inc_idx)) * 100;
    rms_controls = summary_stats(mass_inc_idx, 4);
    plot(error_levels, rms_controls, 'o-', 'Color', mass_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', mass_color); hold on;
end
if ~isempty(mass_dec_idx)
    error_levels = case_info.error_level(valid_cases(mass_dec_idx)) * 100;
    rms_controls = summary_stats(mass_dec_idx, 4);
    plot(error_levels, rms_controls, 's--', 'Color', mass_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', mass_color); hold on;
end
if ~isempty(stiff_inc_idx)
    error_levels = case_info.error_level(valid_cases(stiff_inc_idx)) * 100;
    rms_controls = summary_stats(stiff_inc_idx, 4);
    plot(error_levels, rms_controls, '^-', 'Color', stiffness_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', stiffness_color); hold on;
end
if ~isempty(stiff_dec_idx)
    error_levels = case_info.error_level(valid_cases(stiff_dec_idx)) * 100;
    rms_controls = summary_stats(stiff_dec_idx, 4);
    plot(error_levels, rms_controls, 'v--', 'Color', stiffness_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', stiffness_color); hold on;
end

xlabel('Parameter Mismatch (%)', 'FontSize', 14);
ylabel('RMS Control Effort', 'FontSize', 14);
title('RMS Control vs Parameter Mismatch', 'FontSize', 16, 'FontWeight', 'bold');
legend('Mass +', 'Mass -', 'Stiffness +', 'Stiffness -', 'Location', 'best', 'FontSize', 12);
grid on; set(gca,'FontSize',13);

% Plot 5: Settling Time vs Parameter Mismatch
subplot(1,2,2);
if ~isempty(mass_inc_idx)
    error_levels = case_info.error_level(valid_cases(mass_inc_idx)) * 100;
    settling_times = summary_stats(mass_inc_idx, 5);
    plot(error_levels, settling_times, 'o-', 'Color', mass_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', mass_color); hold on;
end
if ~isempty(mass_dec_idx)
    error_levels = case_info.error_level(valid_cases(mass_dec_idx)) * 100;
    settling_times = summary_stats(mass_dec_idx, 5);
    plot(error_levels, settling_times, 's--', 'Color', mass_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', mass_color); hold on;
end
if ~isempty(stiff_inc_idx)
    error_levels = case_info.error_level(valid_cases(stiff_inc_idx)) * 100;
    settling_times = summary_stats(stiff_inc_idx, 5);
    plot(error_levels, settling_times, '^-', 'Color', stiffness_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', stiffness_color); hold on;
end
if ~isempty(stiff_dec_idx)
    error_levels = case_info.error_level(valid_cases(stiff_dec_idx)) * 100;
    settling_times = summary_stats(stiff_dec_idx, 5);
    plot(error_levels, settling_times, 'v--', 'Color', stiffness_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', stiffness_color); hold on;
end

xlabel('Parameter Mismatch (%)', 'FontSize', 14);
ylabel('Settling Time (s)', 'FontSize', 14);
title('Settling Time vs Parameter Mismatch', 'FontSize', 16, 'FontWeight', 'bold');
legend('Mass +', 'Mass -', 'Stiffness +', 'Stiffness -', 'Location', 'best', 'FontSize', 12);
grid on; set(gca,'FontSize',13);

% % Plot 6: Performance Degradation Summary
% subplot(2,3,6);
% % Calculate normalized performance degradation
% nominal_idx = find(strcmp(case_info.param_type(valid_cases), 'nominal'));
% if ~isempty(nominal_idx)
%     nominal_error = summary_stats(nominal_idx, 1);
% 
%     % Plot performance degradation factor (final_error / nominal_error)
%     if ~isempty(mass_inc_idx)
%         error_levels = case_info.error_level(valid_cases(mass_inc_idx)) * 100;
%         degradation = summary_stats(mass_inc_idx, 1) / nominal_error;
%         semilogy(error_levels, degradation, 'o-', 'Color', mass_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', mass_color); hold on;
%     end
%     if ~isempty(mass_dec_idx)
%         error_levels = case_info.error_level(valid_cases(mass_dec_idx)) * 100;
%         degradation = summary_stats(mass_dec_idx, 1) / nominal_error;
%         semilogy(error_levels, degradation, 's--', 'Color', mass_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', mass_color); hold on;
%     end
%     if ~isempty(stiff_inc_idx)
%         error_levels = case_info.error_level(valid_cases(stiff_inc_idx)) * 100;
%         degradation = summary_stats(stiff_inc_idx, 1) / nominal_error;
%         semilogy(error_levels, degradation, '^-', 'Color', stiffness_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', stiffness_color); hold on;
%     end
%     if ~isempty(stiff_dec_idx)
%         error_levels = case_info.error_level(valid_cases(stiff_dec_idx)) * 100;
%         degradation = summary_stats(stiff_dec_idx, 1) / nominal_error;
%         semilogy(error_levels, degradation, 'v--', 'Color', stiffness_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', stiffness_color); hold on;
%     end
% end
% 
% xlabel('Parameter Mismatch (%)', 'FontSize', 14);
% ylabel('Performance Degradation Factor', 'FontSize', 14);
% title('Performance Degradation (log scale)', 'FontSize', 16, 'FontWeight', 'bold');
% legend('Mass +', 'Mass -', 'Stiffness +', 'Stiffness -', 'Location', 'best', 'FontSize', 12);
% grid on; set(gca,'FontSize',13);

sgtitle('Model Robustness Analysis', 'FontSize', 18, 'FontWeight', 'bold');
saveas(gcf, results_path('plots','robustness_comprehensive_analysis.png'));

%% === FIGURE 2: Control Effort Focus (DEDICATED PLOT) ===
figure('Position', [100, 100, 1200, 800]);

% Subplot 1: Maximum Control vs Parameter Mismatch
subplot(2,2,1);
if ~isempty(mass_inc_idx)
    error_levels = case_info.error_level(valid_cases(mass_inc_idx)) * 100;
    max_controls = summary_stats(mass_inc_idx, 3);
    plot(error_levels, max_controls, 'o-', 'Color', mass_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', mass_color); hold on;
end
if ~isempty(mass_dec_idx)
    error_levels = case_info.error_level(valid_cases(mass_dec_idx)) * 100;
    max_controls = summary_stats(mass_dec_idx, 3);
    plot(error_levels, max_controls, 's--', 'Color', mass_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', mass_color); hold on;
end
if ~isempty(stiff_inc_idx)
    error_levels = case_info.error_level(valid_cases(stiff_inc_idx)) * 100;
    max_controls = summary_stats(stiff_inc_idx, 3);
    plot(error_levels, max_controls, '^-', 'Color', stiffness_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', stiffness_color); hold on;
end
if ~isempty(stiff_dec_idx)
    error_levels = case_info.error_level(valid_cases(stiff_dec_idx)) * 100;
    max_controls = summary_stats(stiff_dec_idx, 3);
    plot(error_levels, max_controls, 'v--', 'Color', stiffness_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', stiffness_color); hold on;
end

xlabel('Parameter Mismatch (%)', 'FontSize', 16);
ylabel('Maximum |Control|', 'FontSize', 16);
title('Peak Control Effort vs Parameter Mismatch', 'FontSize', 18, 'FontWeight', 'bold');
legend('Mass Increase', 'Mass Decrease', 'Stiffness Increase', 'Stiffness Decrease', 'Location', 'best', 'FontSize', 14);
grid on; set(gca,'FontSize',15);

% Subplot 2: RMS Control vs Parameter Mismatch  
subplot(2,2,2);
if ~isempty(mass_inc_idx)
    error_levels = case_info.error_level(valid_cases(mass_inc_idx)) * 100;
    rms_controls = summary_stats(mass_inc_idx, 4);
    plot(error_levels, rms_controls, 'o-', 'Color', mass_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', mass_color); hold on;
end
if ~isempty(mass_dec_idx)
    error_levels = case_info.error_level(valid_cases(mass_dec_idx)) * 100;
    rms_controls = summary_stats(mass_dec_idx, 4);
    plot(error_levels, rms_controls, 's--', 'Color', mass_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', mass_color); hold on;
end
if ~isempty(stiff_inc_idx)
    error_levels = case_info.error_level(valid_cases(stiff_inc_idx)) * 100;
    rms_controls = summary_stats(stiff_inc_idx, 4);
    plot(error_levels, rms_controls, '^-', 'Color', stiffness_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', stiffness_color); hold on;
end
if ~isempty(stiff_dec_idx)
    error_levels = case_info.error_level(valid_cases(stiff_dec_idx)) * 100;
    rms_controls = summary_stats(stiff_dec_idx, 4);
    plot(error_levels, rms_controls, 'v--', 'Color', stiffness_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', stiffness_color); hold on;
end

xlabel('Parameter Mismatch (%)', 'FontSize', 16);
ylabel('RMS Control Effort', 'FontSize', 16);
title('Average Control Effort vs Parameter Mismatch', 'FontSize', 18, 'FontWeight', 'bold');
legend('Mass Increase', 'Mass Decrease', 'Stiffness Increase', 'Stiffness Decrease', 'Location', 'best', 'FontSize', 14);
grid on; set(gca,'FontSize',15);

% Subplot 3: Control Efficiency (Error/Control ratio)
subplot(2,2,[3,4]);
if ~isempty(mass_inc_idx)
    error_levels = case_info.error_level(valid_cases(mass_inc_idx)) * 100;
    efficiency = summary_stats(mass_inc_idx, 1) ./ summary_stats(mass_inc_idx, 4);  % Final error / RMS control
    semilogy(error_levels, efficiency, 'o-', 'Color', mass_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', mass_color); hold on;
end
if ~isempty(mass_dec_idx)
    error_levels = case_info.error_level(valid_cases(mass_dec_idx)) * 100;
    efficiency = summary_stats(mass_dec_idx, 1) ./ summary_stats(mass_dec_idx, 4);
    semilogy(error_levels, efficiency, 's--', 'Color', mass_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', mass_color); hold on;
end
if ~isempty(stiff_inc_idx)
    error_levels = case_info.error_level(valid_cases(stiff_inc_idx)) * 100;
    efficiency = summary_stats(stiff_inc_idx, 1) ./ summary_stats(stiff_inc_idx, 4);
    semilogy(error_levels, efficiency, '^-', 'Color', stiffness_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', stiffness_color); hold on;
end
if ~isempty(stiff_dec_idx)
    error_levels = case_info.error_level(valid_cases(stiff_dec_idx)) * 100;
    efficiency = summary_stats(stiff_dec_idx, 1) ./ summary_stats(stiff_dec_idx, 4);
    semilogy(error_levels, efficiency, 'v--', 'Color', stiffness_color, 'LineWidth', line_width, 'MarkerSize', marker_size, 'MarkerFaceColor', stiffness_color); hold on;
end

xlabel('Parameter Mismatch (%)', 'FontSize', 16);
ylabel('Control Efficiency (Error/Control)', 'FontSize', 16);
title('Control Efficiency vs Parameter Mismatch (log scale)', 'FontSize', 18, 'FontWeight', 'bold');
legend('Mass Increase', 'Mass Decrease', 'Stiffness Increase', 'Stiffness Decrease', 'Location', 'best', 'FontSize', 14);
grid on; set(gca,'FontSize',15);

sgtitle('Control Effort Analysis: Mass vs Stiffness Parameter Variations', 'FontSize', 20, 'FontWeight', 'bold');
saveas(gcf, results_path('plots','robustness_control_effort_analysis.png'));

%% === Summary Statistics Table ===
fprintf('\nGenerating summary statistics table...\n');

fprintf('\n');
fprintf('================================================================================\n');
fprintf('                      MODEL ROBUSTNESS SUMMARY                                 \n');
fprintf('================================================================================\n');
fprintf('%-25s | FinalErr | MaxErr  | MaxCtrl | RMSCtrl | Settle\n', 'Case');
fprintf('================================================================================\n');

for i = 1:length(valid_cases)
    fprintf('%-25s | %8.5f | %7.4f | %7.2f | %7.3f | %6.2f\n', ...
        case_descriptions{i}(1:min(25,end)), ...
        summary_stats(i, 1), ...
        summary_stats(i, 2), ...
        summary_stats(i, 3), ...
        summary_stats(i, 4), ...
        summary_stats(i, 5));
end

fprintf('================================================================================\n');
fprintf('Legend: FinalErr=Final Target Error, MaxErr=Maximum Error,\n');
fprintf('        MaxCtrl=Max |Control|, RMSCtrl=RMS Control Effort,\n');
fprintf('        Settle=Settling Time (s)\n');
fprintf('================================================================================\n');

% Save summary table
summary_table = table(case_descriptions, summary_stats(:,1), summary_stats(:,2), ...
                     summary_stats(:,3), summary_stats(:,4), summary_stats(:,5), ...
                     'VariableNames', {'Case', 'FinalError', 'MaxError', ...
                     'MaxControl', 'RMSControl', 'SettlingTime'});
writetable(summary_table, results_path('notes','robustness_analysis_summary.csv'));

fprintf('\nSummary table saved to: robustness_analysis_summary.csv\n');

% Identify most/least robust cases
[min_final_error, best_case_idx] = min(summary_stats(:, 1));
[max_final_error, worst_case_idx] = max(summary_stats(:, 1));

fprintf('\n=== ROBUSTNESS ANALYSIS INSIGHTS ===\n');
fprintf('Most robust case: %s (Final error: %.6f)\n', ...
        case_descriptions{best_case_idx}, min_final_error);
fprintf('Least robust case: %s (Final error: %.6f)\n', ...
        case_descriptions{worst_case_idx}, max_final_error);

% Parameter sensitivity ranking
param_sensitivity = struct();
for i = 1:length(param_types)
    param_type = param_types{i};
    if strcmp(param_type, 'nominal'), continue; end
    
    indices = param_groups.(param_type);
    if ~isempty(indices)
        avg_final_error = mean(summary_stats(indices, 1));
        param_sensitivity.(param_type) = avg_final_error;
    end
end

fprintf('\nParameter sensitivity ranking (average final error):\n');
param_names = fieldnames(param_sensitivity);
param_errors = cell2mat(struct2cell(param_sensitivity));
[sorted_errors, sort_idx] = sort(param_errors, 'descend');

for i = 1:length(param_names)
    fprintf('  %d. %s: %.6f\n', i, strrep(param_names{sort_idx(i)}, '_', ' '), sorted_errors(i));
end

% Additional analysis for mass vs stiffness sensitivity
mass_cases = contains(case_info.param_type(valid_cases), 'mass');
stiffness_cases = contains(case_info.param_type(valid_cases), 'stiffness');

if any(mass_cases) && any(stiffness_cases)
    mass_avg_error = mean(summary_stats(mass_cases, 1));
    stiffness_avg_error = mean(summary_stats(stiffness_cases, 1));
    
    fprintf('\nDetailed sensitivity analysis:\n');
    fprintf('  Mass variations average error: %.6f\n', mass_avg_error);
    fprintf('  Stiffness variations average error: %.6f\n', stiffness_avg_error);
    
    if mass_avg_error > stiffness_avg_error
        fprintf('  → Controller is MORE sensitive to mass variations\n');
    else
        fprintf('  → Controller is MORE sensitive to stiffness variations\n');
    end
end

fprintf('\n=== MODEL ROBUSTNESS ANALYSIS COMPLETE ===\n');
fprintf('Generated individual plots for %d cases in %s\n', length(valid_cases), plots_dir);
fprintf('Generated files:\n');
fprintf('  - %s/robustness_case_*.png\n', plots_dir);
fprintf('  - %s\n', results_path('plots','robustness_comparative_analysis.png'));
fprintf('  - %s\n', results_path('notes','robustness_analysis_summary.csv'));
fprintf('=======================================================\n');
