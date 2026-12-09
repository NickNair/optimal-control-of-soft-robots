%% Plot Nominal Simulation Results
% Script to generate plots from nominal_results.csv
% Replicates the plotting functionality from the main MATLAB script

%% Clean Start
clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('SIP');


% Add paths (adjust as needed for your setup)

%% === SIP Model Setup (for plot_robot function) ===

% Model properties (matching your original script)
prop.L = 1;                    % Length
prop.B = @(X) [0 0 ; 1 X  ; zeros(4, 2)]; % Curvature basis function

% Curvature basis function
prop.ndof = 2;                 % Degrees of freedom
prop.np = 10;                  % Number of discretization points
prop.h = 0.01;                 % Spatial step
prop.xi_star = [0;0;0;1;0;0];  % Desired strain

% Initial transformation matrix
prop.g_X_init = eye(4);
prop.g_X_init(:,1) = [0; 0; 1; 0];
prop.g_X_init(:,3) = [-1; 0; 0; 0];

% Material properties
prop.E = 1e6;                  % Young's modulus
prop.v = 0.5;                  % Poisson's ratio
prop.G = prop.E / (2*(1 + prop.v));  % Shear modulus

% Geometry and mass/inertia
prop.r = 0.03;
Jy = (pi/4)*prop.r^4;
Jz = Jy; Jx = Jy + Jz;
A = pi*prop.r^2;
prop.M_bar = 1e3 * diag([Jx, Jy, Jz, A, A, A]);
prop.Sigma = diag([prop.G*Jx, prop.E*Jy, prop.E*Jz, A*prop.E, A*prop.G, A*prop.G]);
prop.Upsilon = 1e4 * diag([Jx, 3*Jy, 3*Jz, 3*A, A, A]);

% System matrices
prop.K = computeK(prop);
prop.D = computeD(prop);
prop.G_bar = [0; 0; 0; 0; 0; -9.81];  % Gravity vector
prop.dist = 0;
prop.dt = 0.01;

%% Load Data
fprintf('=== LOADING NOMINAL SIMULATION DATA ===\n');

% Try to load the CSV file
try
    data = readmatrix(data_path('nominal_results.csv'));
    fprintf('Successfully loaded data with %d rows and %d columns\n', size(data,1), size(data,2));
catch
    try
        data = readmatrix(data_path('nominal_results.csv'));
        fprintf('Successfully loaded data with %d rows and %d columns\n', size(data,1), size(data,2));
    catch
        error('Could not find nominal_results.csv. Please run the nominal simulation first.');
    end
end

% Extract data (based on the CSV headers from the C++ script)
% Headers: time,q1,q2,q1_dot,q2_dot,position_error_norm,velocity_error_norm,u1,control_effort,total_cost,running_cost,terminal_cost,iterations,solve_time_ms,cost_reduction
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
iterations = data(:, 13);
solve_time_ms = data(:, 14);
cost_reduction = data(:, 15);

N = length(time);
fprintf('Simulation duration: %.2f seconds\n', time(end));
fprintf('Number of time steps: %d\n', N);

%% === PLOT 1: States and Control (matching your original style) ===
fprintf('\nGenerating states and control plots...\n');

figure('Position', [100, 100, 1200, 500]);

% States plot
subplot(1,2,1);
plot(time, q1, 'b', 'LineWidth', 4); hold on;
plot(time, q2, 'g', 'LineWidth', 4);
plot(time, zeros(size(time)), 'k--', 'LineWidth', 2); % Target (zero)
xlabel('$t \ (s)$','Interpreter','latex');
ylabel('$q_1(t), q_2(t)$','Interpreter','latex');
title('State Evolution');
legend({'$q_1$', '$q_2$', 'Target'}, 'Interpreter','latex');
grid on; set(gca,'FontSize',20);

% Control plot
subplot(1,2,2);
plot(time(10:end), u1(10:end), 'r', 'LineWidth', 4);
xlabel('$t \ (s)$','Interpreter','latex');
ylabel('$u(t)$','Interpreter','latex');
title('Control Input Over Time');
grid on; set(gca,'FontSize',20);

% Save figure
saveas(gcf, results_path('plots','nominal_states_control.png'));

%% === PLOT 2: Error Evolution ===
fprintf('Generating error plots...\n');

figure('Position', [150, 150, 1000, 600]);

% Position error
subplot(2,1,1);
semilogy(time, pos_error_norm, 'b', 'LineWidth', 3);
xlabel('$t \ (s)$','Interpreter','latex');
ylabel('Position Error Norm','Interpreter','latex');
title('Tracking Error Evolution');
grid on; set(gca,'FontSize',16);

% Velocity error  
subplot(2,1,2);
semilogy(time, vel_error_norm, 'r', 'LineWidth', 3);
xlabel('$t \ (s)$','Interpreter','latex');
ylabel('Velocity Error Norm','Interpreter','latex');
grid on; set(gca,'FontSize',16);

% Save figure
saveas(gcf, results_path('plots','nominal_errors.png'));

%% === PLOT 3: Cost Evolution ===
fprintf('Generating cost plots...\n');

figure('Position', [200, 200, 1000, 400]);
plot(time, total_cost, 'color', [0.5 0 0.8], 'LineWidth', 3);
xlabel('$t \ (s)$','Interpreter','latex');
ylabel('Total Cost','Interpreter','latex');
title('Cost Evolution Over Time');
grid on; set(gca,'FontSize',16);

% Save figure
saveas(gcf, results_path('plots','nominal_cost.png'));

%% === PLOT 4: Solver Performance ===
fprintf('Generating solver performance plots...\n');

figure('Position', [250, 250, 1200, 400]);

subplot(1,2,1);
plot(time, solve_time_ms, 'color', [0.8 0.4 0], 'LineWidth', 2);
xlabel('$t \ (s)$','Interpreter','latex');
ylabel('Solve Time (ms)','Interpreter','latex');
title('Solver Performance');
grid on; set(gca,'FontSize',16);

subplot(1,2,2);
plot(time, iterations, 'color', [0.2 0.6 0.8], 'LineWidth', 2);
xlabel('$t \ (s)$','Interpreter','latex');
ylabel('Iterations','Interpreter','latex');
title('Solver Iterations');
grid on; set(gca,'FontSize',16);

% Save figure
saveas(gcf, results_path('plots','nominal_solver_stats.png'));

%% === ROBOT VISUALIZATION using plot_robot function ===
fprintf('Generating robot visualization...\n');

% Prepare data for plot_robot function (states only)
X_sim = [q1, q2, q1_dot, q2_dot];

% Set properties for robot visualization
prop.E = 1e6;
prop.title = "Nominal Simulation - Soft Link NMPC";
prop.video_filename = "nominal_simulation_robot_2D";


% Call plot_robot function (assuming it exists in your path)
prop.video=1;
plot_robot(X_sim, prop, 1:1999);
fprintf('Robot visualization completed successfully.\n');


%% === SUMMARY STATISTICS ===
fprintf('\n');
fprintf('======================================================\n');
fprintf('               NOMINAL SIMULATION SUMMARY            \n');
fprintf('======================================================\n');
fprintf('Simulation duration: %.2f seconds\n', time(end));
fprintf('Number of time steps: %d\n', N);
fprintf('Timestep: %.4f seconds\n', time(2)-time(1));
fprintf('Final position error: %.6f\n', pos_error_norm(end));
fprintf('Final velocity error: %.6f\n', vel_error_norm(end));
fprintf('Maximum |control|: %.3f\n', max(abs(u1)));
fprintf('RMS control effort: %.3f\n', sqrt(mean(u1.^2)));
fprintf('Final cost: %.3f\n', total_cost(end));
fprintf('Average solve time: %.2f ms\n', mean(solve_time_ms));
fprintf('Max solve time: %.2f ms\n', max(solve_time_ms));

% Settling time analysis (5% of initial error)
settling_threshold = 0.05 * pos_error_norm(1);
settling_idx = find(pos_error_norm < settling_threshold, 1);
if ~isempty(settling_idx)
    fprintf('Settling time (5%% of initial): %.2f seconds\n', time(settling_idx));
else
    fprintf('System did not settle within simulation time\n');
end

% Check if system reached steady state
final_error_avg = mean(pos_error_norm(end-min(100,N-1):end));
fprintf('Final average position error: %.6f\n', final_error_avg);

fprintf('======================================================\n');
fprintf('Plots saved as PNG files in current directory\n');
fprintf('======================================================\n');

%% Create combined summary figure
% Bigger text, LaTeX labels, and rename "Modal Coords" -> "States"
fprintf('Creating summary figure...\n');

% Global styling (LaTeX everywhere)
set(groot,'defaultTextInterpreter','latex');
set(groot,'defaultAxesTickLabelInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');

% Sizes
ax_fs    = 25;   % axis tick font size
label_fs = 20;   % x/y label size
title_fs = 20;   % title size
leg_fs   = 20;   % legend size
lw       = 3;    % line width


figure;

% ===================== States =====================
subplot(2,3,1);
plot(time, q1, 'b', 'LineWidth', lw); hold on;
plot(time, q2, 'g', 'LineWidth', lw);
xlabel('$t~[\mathrm{s}]$','FontSize',label_fs);
ylabel('States','FontSize',label_fs);          % renamed from "Modal Coords"
title('State Evolution','FontSize',title_fs);
legend({'$q_1$','$q_2$'},'Location','best','FontSize',leg_fs, 'Box','off');
grid on; box on; set(gca,'FontSize',ax_fs);

% ===================== Control =====================
subplot(2,3,2);
plot(time(10:end), u1(10:end), 'r', 'LineWidth', lw);
xlabel('$t~[\mathrm{s}]$','FontSize',label_fs);
ylabel('Control $u$','FontSize',label_fs);
title('Control Input','FontSize',title_fs);
grid on; box on; set(gca,'FontSize',ax_fs);

% ===================== Errors =====================
subplot(2,3,3);
semilogy(time, pos_error_norm, 'b', 'LineWidth', lw); hold on;
semilogy(time, vel_error_norm, 'r', 'LineWidth', lw);
xlabel('$t~[\mathrm{s}]$','FontSize',label_fs);
ylabel('Error norm','FontSize',label_fs);
legend({'Position','Velocity'},'Location','best','FontSize',leg_fs,'Box','off');
grid on; box on; set(gca,'FontSize',ax_fs);

% ===================== Cost =====================
subplot(2,3,4);
plot(time, total_cost, 'Color', [0.5 0 0.8], 'LineWidth', lw);
xlabel('$t~[\mathrm{s}]$','FontSize',label_fs);
ylabel('Cost $J$','FontSize',label_fs);
title('Total Cost','FontSize',title_fs);
grid on; box on; set(gca,'FontSize',ax_fs);

% ===================== Solver time =====================
subplot(2,3,5);
plot(time(2:end), solve_time_ms(2:end), 'Color', [0.8 0.4 0], 'LineWidth', lw);
xlabel('$t~[\mathrm{s}]$','FontSize',label_fs);
ylabel('Solve time [ms]','FontSize',label_fs);
title('Solver Performance','FontSize',title_fs);
grid on; box on; set(gca,'FontSize',ax_fs);

% ===================== Phase portrait =====================
subplot(2,3,6);
plot(q1, q2, 'b', 'LineWidth', lw); hold on;
plot(q1(1),  q2(1),  'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g');
plot(q1(end),q2(end),'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
plot(0,0,'kx','MarkerSize',10,'LineWidth',3);
xlabel('$q_1$','FontSize',label_fs);
ylabel('$q_2$','FontSize',label_fs);
title('Phase Portrait','FontSize',title_fs);
legend({'Trajectory','Start','End','Target'},'Location','best','FontSize',leg_fs,'Box','off');
grid on; box on; axis equal; set(gca,'FontSize',ax_fs);

% Save high-res
print(gcf,results_path('plots','nominal_simulation_summary.png'),'-dpng','-r400');
fprintf('Analysis complete!\n');
