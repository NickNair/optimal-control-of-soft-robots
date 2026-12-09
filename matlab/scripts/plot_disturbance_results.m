%% Plot Disturbance Rejection Results
% Script to generate individual plots for each disturbance test case
% Creates separate figures for states, control, cost, and phase plots for each case

%% Clean Start
clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('SIP');


% Add paths (adjust as needed for your setup)

%% === Load Test Case Summary ===
fprintf('=== DISTURBANCE REJECTION ANALYSIS ===\n');

% Define test case information (matching C++ script)
test_cases = {
    struct('id', 1, 'name', 'Small_Force_Tip', 'description', 'Small Force at Tip (3N)', 'gp', 9, 'force', 3.0, 'start_time', 5.0, 'end_time', 5.5);
    struct('id', 2, 'name', 'Medium_Force_Tip', 'description', 'Medium Force at Tip (8N)', 'gp', 9, 'force', 8.0, 'start_time', 5.0, 'end_time', 5.5);
    struct('id', 3, 'name', 'Large_Force_Tip', 'description', 'Large Force at Tip (15N)', 'gp', 9, 'force', 15.0, 'start_time', 5.0, 'end_time', 5.5);
    struct('id', 4, 'name', 'Medium_Force_Middle', 'description', 'Medium Force at Middle (8N)', 'gp', 5, 'force', 8.0, 'start_time', 5.0, 'end_time', 5.5);
    struct('id', 5, 'name', 'Medium_Force_Base', 'description', 'Medium Force at Base (8N)', 'gp', 1, 'force', 8.0, 'start_time', 5.0, 'end_time', 5.5);
    struct('id', 6, 'name', 'Moment_Tip', 'description', 'Moment at Tip (5Nm)', 'gp', 9, 'force', 5.0, 'start_time', 5.0, 'end_time', 5.5);
    struct('id', 7, 'name', 'Combined_Force_Moment_Tip', 'description', 'Combined Force+Moment', 'gp', 9, 'force', 6.0, 'start_time', 5.0, 'end_time', 5.5);
    struct('id', 8, 'name', 'Long_Duration_Force', 'description', 'Long Duration (1s)', 'gp', 7, 'force', 10.0, 'start_time', 5.0, 'end_time', 6.0);
    struct('id', 9, 'name', 'Multiple_Pulses', 'description', 'Multiple Pulses', 'gp', 8, 'force', 12.0, 'start_time', 4.0, 'end_time', 4.2);
    struct('id', 10, 'name', 'Late_Disturbance', 'description', 'Late Disturbance', 'gp', 6, 'force', 8.0, 'start_time', 12.0, 'end_time', 12.5);
};

num_cases = length(test_cases);
fprintf('Found %d test cases to analyze\n', num_cases);

%% === Load All Data ===
all_data = cell(num_cases, 1);
valid_cases = [];

for i = 1:num_cases
    filename = data_path(sprintf('disturbance_case_%d_%s.csv', ...
                      test_cases{i}.id, test_cases{i}.name));
    
    if exist(filename, 'file')
        try
            data = readmatrix(filename);
            all_data{i} = data;
            valid_cases = [valid_cases, i];
            fprintf('Loaded case %d: %s (%d samples)\n', i, test_cases{i}.description, size(data,1));
        catch ME
            fprintf('Warning: Could not load case %d: %s\n', i, ME.message);
        end
    else
        % Try alternative path
        filename_alt = data_path(sprintf('disturbance_case_%d_%s.csv', ...
                              test_cases{i}.id, test_cases{i}.name));
        if exist(filename_alt, 'file')
            try
                data = readmatrix(filename_alt);
                all_data{i} = data;
                valid_cases = [valid_cases, i];
                fprintf('Loaded case %d: %s (%d samples)\n', i, test_cases{i}.description, size(data,1));
            catch ME
                fprintf('Warning: Could not load case %d: %s\n', i, ME.message);
            end
        else
            fprintf('Warning: Could not find file for case %d\n', i);
        end
    end
end

if isempty(valid_cases)
    error('No valid test case data found. Please run disturbance_rejection executable first.');
end

fprintf('Successfully loaded %d cases\n', length(valid_cases));

%% === Setup Model Properties (for robot visualization) ===
% Model properties (same as nominal script)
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
prop.Sigma = diag([prop.G*Jx, prop.E*Jy, prop.E*Jz, A*prop.E, A*prop.G, A*prop.G]);
prop.Upsilon = 1e4 * diag([Jx, 3*Jy, 3*Jz, 3*A, A, A]);

try
    prop.K = computeK(prop);
    prop.D = computeD(prop);
catch
    fprintf('Warning: Could not compute K and D matrices\n');
end

prop.G_bar = [0; 0; 0; 0; 0; -9.81];
prop.dt = 0.01;

%% === Generate Individual Plots for Each Case ===
fprintf('\nGenerating individual plots for each case...\n');

% Create directory for individual case plots
plots_dir = results_path('plots', 'individual_case_plots');
if ~exist(plots_dir, 'dir')
    mkdir(plots_dir);
end

% Initialize summary statistics for table
summary_stats = zeros(length(valid_cases), 6);  
case_names = cell(length(valid_cases), 1);

for case_num = 4
    case_idx = valid_cases(case_num);
    data = all_data{case_idx};
    case_info = test_cases{case_idx};
    
    fprintf('Generating plots for Case %d: %s\n', case_idx, case_info.description);
    
    % Extract data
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
    disturbance_active = data(:, 13);
    
    % Get disturbance timing
    dist_start = case_info.start_time
    dist_end = case_info.end_time
    if strcmp(case_info.name, 'Multiple_Pulses')
        dist_start2 = 8.0;
        dist_end2 = 8.2;
    end
    % % % 
    % Create individual figure for this case
    % % fig = figure('Position', [100 + 50*case_num, 100 + 30*case_num, 1400, 1000]);
    % fig.Name = sprintf('Case %d: %s', case_idx, case_info.description);
    % 
    % % States plot
    % subplot(1,2,case_num-2);
    % plot(time, q1, 'b', 'LineWidth', 2.5); hold on;
    % plot(time, q2, 'r', 'LineWidth', 2.5);
    % plot(time, zeros(size(time)), 'k--', 'LineWidth', 1);

    % Add disturbance regions
    % y_lim = [min([q1; q2]) - 0.5, max([q1; q2]) + 0.5];
    % fill([dist_start dist_end dist_end dist_start], [y_lim(1) y_lim(1) y_lim(2) y_lim(2)], ...
    %      'red', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    % 
    % if strcmp(case_info.name, 'Multiple_Pulses')
    %     fill([dist_start2 dist_end2 dist_end2 dist_start2], [y_lim(1) y_lim(1) y_lim(2) y_lim(2)], ...
    %          'red', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    % end
    % 
    % xlabel('Time (s)', 'FontSize', 20);
    % ylabel('States', 'FontSize', 20);
    % title('State Evolution Case ',case_idx, 'FontSize', 14);
    % legend('q_1', 'q_2', 'Target', 'Disturbance', 'Location', 'best','FontSize',5);
    % grid on; set(gca,'FontSize',11);
    % ylim(y_lim);

    % Control plot
    % subplot(2,3,2);
    % plot(time, u1, 'g', 'LineWidth', 2.5);
    % 
    % % Add disturbance regions
    % y_lim = [min(u1) - 0.1*abs(min(u1)), max(u1) + 0.1*abs(max(u1))];
    % % fill([dist_start dist_end dist_end dist_start], [y_lim(1) y_lim(1) y_lim(2) y_lim(2)], ...
    % %      'red', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    % % 
    % % if strcmp(case_info.name, 'Multiple_Pulses')
    % %     fill([dist_start2 dist_end2 dist_end2 dist_start2], [y_lim(1) y_lim(1) y_lim(2) y_lim(2)], ...
    % %          'red', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    % % end
    % 
    % xlabel('Time (s)', 'FontSize', 12);
    % ylabel('Control Input u(t)', 'FontSize', 12);
    % title('Control Response', 'FontSize', 14);
    % grid on; set(gca,'FontSize',11);
    % ylim(y_lim);
    % 
    % % Cost plot
    % subplot(2,3,3);
    % plot(time, total_cost, 'color', [0.5 0 0.8], 'LineWidth', 2.5);
    % 
    % % Add disturbance regions
    % y_lim = [min(total_cost) - 0.1*abs(min(total_cost)), max(total_cost) + 0.1*abs(max(total_cost))];
    % % fill([dist_start dist_end dist_end dist_start], [y_lim(1) y_lim(1) y_lim(2) y_lim(2)], ...
    % %      'red', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    % % 
    % % if strcmp(case_info.name, 'Multiple_Pulses')
    % %     fill([dist_start2 dist_end2 dist_end2 dist_start2], [y_lim(1) y_lim(1) y_lim(2) y_lim(2)], ...
    % %          'red', 'FaceAlpha', 0.2, 'EdgeColor', 'none');
    % % end
    % 
    % xlabel('Time (s)', 'FontSize', 12);
    % ylabel('Total Cost', 'FontSize', 12);
    % title('Cost Evolution', 'FontSize', 14);
    % grid on; set(gca,'FontSize',11);
    % ylim(y_lim);
    % 
    % % Error evolution plot
    % subplot(2,3,4);
    % semilogy(time, pos_error_norm, 'b', 'LineWidth', 2.5); hold on;
    % semilogy(time, vel_error_norm, 'r', 'LineWidth', 2.5);
    % 
    % % Add disturbance timing lines
    % y_lim = [min([pos_error_norm; vel_error_norm]) * 0.5, max([pos_error_norm; vel_error_norm]) * 2];
    % xline(dist_start, 'k--', 'LineWidth', 1.5);
    % xline(dist_end, 'k--', 'LineWidth', 1.5);
    % 
    % if strcmp(case_info.name, 'Multiple_Pulses')
    %     xline(dist_start2, 'k--', 'LineWidth', 1.5);
    %     xline(dist_end2, 'k--', 'LineWidth', 1.5);
    % end
    % 
    % xlabel('Time (s)', 'FontSize', 12);
    % ylabel('Error Norm', 'FontSize', 12);
    % title('Tracking Error Evolution', 'FontSize', 14);
    % legend('Position Error', 'Velocity Error', 'Location', 'best');
    % grid on; set(gca,'FontSize',11);
    % ylim(y_lim);
    % 
    % % Phase plot
    % subplot(2,3,5);
    % plot(q1, q2, 'b', 'LineWidth', 2); hold on;
    % plot(q1(1), q2(1), 'go', 'MarkerSize', 10, 'MarkerFaceColor', 'g');
    % plot(q1(end), q2(end), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
    % plot(0, 0, 'kx', 'MarkerSize', 12, 'LineWidth', 3);
    % 
    % % Mark trajectory during disturbance
    % dist_indices = find(disturbance_active > 0);
    % if ~isempty(dist_indices)
    %     plot(q1(dist_indices), q2(dist_indices), 'r', 'LineWidth', 4);
    % end
    % 
    % xlabel('q_1', 'FontSize', 12);
    % ylabel('q_2', 'FontSize', 12);
    % title('Phase Portrait', 'FontSize', 14);
    % legend('Trajectory', 'Start', 'End', 'Target', 'During Disturbance', 'Location', 'best');
    % grid on; set(gca,'FontSize',11);
    % axis equal;
    % 
    % % Disturbance indicator plot
    % subplot(2,3,6);
    % yyaxis left
    % plot(time, pos_error_norm, 'b', 'LineWidth', 2.5);
    % ylabel('Position Error', 'Color', 'b', 'FontSize', 12);
    % 
    % yyaxis right
    % plot(time, disturbance_active * case_info.force, 'r', 'LineWidth', 3);
    % ylabel('Disturbance Magnitude', 'Color', 'r', 'FontSize', 12);
    % 
    % xlabel('Time (s)', 'FontSize', 12);
    % title('Disturbance vs Error Response', 'FontSize', 14);
    % grid on; set(gca,'FontSize',11);

    %Add case information as text
    % sgtitle("Disturbance Rejection Tests Cases 1 to 6", ...
    %         'FontSize', 16, 'FontWeight', 'bold');
    % 
    % % Save individual case plot
    % filename = sprintf('individual_case_plots/case_%d_%s.png', case_idx, case_info.name);
    % saveas(gcf, filename);
    % 
    % Calculate summary statistics for this case
    case_names{case_num} = case_info.description;

    % Find disturbance period
    disturb_indices = find(disturbance_active > 0);
    if ~isempty(disturb_indices)
        disturb_start_idx = disturb_indices(1);
        disturb_end_idx = disturb_indices(end);
        disturb_end_time = time(disturb_end_idx);

        % Max error during and after disturbance
        summary_stats(case_num, 1) = max(pos_error_norm(disturb_start_idx:end));

        % Recovery time (error < 10% of max)
        max_error = summary_stats(case_num, 1);
        recovery_threshold = 0.1 * max_error;
        post_disturb_idx = find(time > disturb_end_time + 0.5);
        recovery_candidates = find(pos_error_norm(post_disturb_idx) < recovery_threshold);
        if ~isempty(recovery_candidates)
            summary_stats(case_num, 2) = time(post_disturb_idx(recovery_candidates(1))) - disturb_end_time;
        else
            summary_stats(case_num, 2) = NaN;
        end
    else
        summary_stats(case_num, 1) = max(pos_error_norm);
        summary_stats(case_num, 2) = NaN;
    end

    % Control statistics
    summary_stats(case_num, 3) = max(abs(u1));
    summary_stats(case_num, 4) = sqrt(mean(u1.^2));
    summary_stats(case_num, 5) = pos_error_norm(end);

    % Settling time (5% of initial error)
    settling_threshold = 0.05 * pos_error_norm(1);
    settling_idx = find(pos_error_norm < settling_threshold, 1);
    if ~isempty(settling_idx)
        summary_stats(case_num, 6) = time(settling_idx);
    else
        summary_stats(case_num, 6) = NaN;
    end
    
    % Use plot_robot for robot animation
    try
        X_sim = [q1, q2, q1_dot, q2_dot];
        prop.title = sprintf("Case %d: %s", case_idx, case_info.description);
        prop.video_filename = sprintf("disturbance_case_%d_%s", case_idx, case_info.name);
        prop.video=1;
        plot_robot(X_sim, prop, 1:1:1999);
        fprintf('  Robot animation created successfully\n');
    catch ME
        fprintf('  Warning: Robot animation failed: %s\n', ME.message);
    end
end

%% === ANALYSIS SUMMARY TABLE ===
fprintf('\nGenerating analysis summary table...\n');

% Display summary table
fprintf('\n');
fprintf('============================================================================\n');
fprintf('                      DISTURBANCE REJECTION SUMMARY                        \n');
fprintf('============================================================================\n');
fprintf('%-25s | MaxErr | RecTime | MaxCtrl | RMSCtrl | FinalErr | Settle\n', 'Case');
fprintf('============================================================================\n');

for i = 1:length(valid_cases)
    fprintf('%-25s | %6.4f | %7.2f | %7.2f | %7.3f | %8.5f | %6.2f\n', ...
        case_names{i}(1:min(25,end)), ...
        summary_stats(i, 1), ...
        summary_stats(i, 2), ...
        summary_stats(i, 3), ...
        summary_stats(i, 4), ...
        summary_stats(i, 5), ...
        summary_stats(i, 6));
end

fprintf('============================================================================\n');
fprintf('Legend: MaxErr=Max Position Error, RecTime=Recovery Time (s),\n');
fprintf('        MaxCtrl=Max |Control|, RMSCtrl=RMS Control Effort,\n');
fprintf('        FinalErr=Final Error, Settle=Settling Time (s)\n');
fprintf('============================================================================\n');

% Save summary to file
summary_table = table(case_names, summary_stats(:,1), summary_stats(:,2), ...
                     summary_stats(:,3), summary_stats(:,4), summary_stats(:,5), ...
                     summary_stats(:,6), ...
                     'VariableNames', {'Case', 'MaxError', 'RecoveryTime', ...
                     'MaxControl', 'RMSControl', 'FinalError', 'SettlingTime'});
writetable(summary_table, results_path('notes','disturbance_analysis_summary.csv'));

fprintf('\nSummary table saved to: %s\n', results_path('notes','disturbance_analysis_summary.csv'));

fprintf('\n=== DISTURBANCE REJECTION ANALYSIS COMPLETE ===\n');
fprintf('Generated individual plots for %d cases in %s\n', length(valid_cases), plots_dir);
fprintf('Each case includes:\n');
fprintf('  - State evolution with disturbance regions highlighted\n');
fprintf('  - Control response with disturbance timing\n');
fprintf('  - Cost evolution during disturbance\n');
fprintf('  - Error tracking (position and velocity)\n');
fprintf('  - Phase portrait with disturbance trajectory highlighted\n');
fprintf('  - Disturbance vs error response comparison\n');
fprintf('  - Robot animations using plot_robot function\n');
fprintf('\nGenerated files:\n');
fprintf('  - %s/case_*.png (individual case plots)\n', plots_dir);
fprintf('  - %s (performance summary)\n', results_path('notes','disturbance_analysis_summary.csv'));
fprintf('========================================================\n');
