%% Plot Nominal Simulation Results
% Script to generate plots from nominal_results.csv
% Replicates the plotting functionality from the main MATLAB script

%% Clean Start
clear; clc; close all;

% Add paths (adjust as needed for your setup)
addpath("../models/SIP");
addpath("../models/SIP/gvs/");
addpath("../models/SIP/utils/");
addpath("../controllers/");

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
    data = readmatrix('../results_scripts/nominal_results.csv');
    fprintf('Successfully loaded data with %d rows and %d columns\n', size(data,1), size(data,2));
catch
    try
        data = readmatrix('nominal_results.csv');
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
plot(time, u1, 'r', 'LineWidth', 4);
xlabel('$t \ (s)$','Interpreter','latex');
ylabel('$u(t)$','Interpreter','latex');
title('Control Input Over Time');
grid on; set(gca,'FontSize',20);

% Save figure
saveas(gcf, 'nominal_states_control.png');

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
saveas(gcf, 'nominal_errors.png');

%% === PLOT 3: Cost Evolution ===
fprintf('Generating cost plots...\n');

figure('Position', [200, 200, 1000, 400]);
plot(time, total_cost, 'color', [0.5 0 0.8], 'LineWidth', 3);
xlabel('$t \ (s)$','Interpreter','latex');
ylabel('Total Cost','Interpreter','latex');
title('Cost Evolution Over Time');
grid on; set(gca,'FontSize',16);

% Save figure
saveas(gcf, 'nominal_cost.png');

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
saveas(gcf, 'nominal_solver_stats.png');

%% === ROBOT VISUALIZATION using plot_robot function ===
fprintf('Generating robot visualization...\n');

% Prepare data for plot_robot function (states only)
X_sim = [q1, q2, q1_dot, q2_dot];

% Set properties for robot visualization
prop.E = 1e6;
prop.title = "Nominal Simulation - Soft Link NMPC";
prop.video_filename = "nominal_simulation_robot";

% Call plot_robot function (assuming it exists in your path)
try
    plot_robot(X_sim, prop, 1:length(time));
    fprintf('Robot visualization completed successfully.\n');
catch ME
    fprintf('Warning: plot_robot function failed: %s\n', ME.message);
    fprintf('Make sure plot_robot.m is in your MATLAB path.\n');
    
    % Alternative: Simple robot shape plot at key time instances
    fprintf('Creating alternative robot shape visualization...\n');
    
    figure('Position', [300, 300, 1200, 800]);
    time_instances = round(linspace(1, N, 6));
    
    for i = 1:6
        subplot(2, 3, i);
        idx = time_instances(i);
        
        % Simple robot visualization (you can replace this with your FK function)
        try
            [points,~,~,~,~] = FK([q1(idx); q2(idx)], prop);
            plot(points(1, :), points(3, :), 'LineWidth', 4);
            hold on;
            plot(points(1, 1), points(3, 1), 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k'); % Base
            plot(points(1, end), points(3, end), 'ro', 'MarkerSize', 6, 'MarkerFaceColor', 'r'); % Tip
            axis equal; grid on;
            xlim([-1.2 1.2]); ylim([-0.2 1.2]);
            title(sprintf('t = %.2f s', time(idx)));
            xlabel('x (m)'); ylabel('z (m)');
        catch
            % Very simple visualization if FK is not available
            s = linspace(0, 1, 10);
            x = q1(idx) * s + q2(idx) * s.^2;
            z = s;
            plot(x, z, 'b-', 'LineWidth', 3);
            axis equal; grid on;
            xlim([-1 1]); ylim([0 1.2]);
            title(sprintf('t = %.2f s (simplified)', time(idx)));
            xlabel('x (m)'); ylabel('z (m)');
        end
    end
    
    % Save figure
    saveas(gcf, 'nominal_robot_shapes.png');
end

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
fprintf('Creating summary figure...\n');

figure('Position', [50, 50, 1400, 1000]);

% States
subplot(3,2,1);
plot(time, q1, 'b', 'LineWidth', 2); hold on;
plot(time, q2, 'g', 'LineWidth', 2);
xlabel('Time (s)'); ylabel('Modal Coords');
title('State Evolution'); legend('q_1', 'q_2');
grid on;

% Control
subplot(3,2,2);
plot(time, u1, 'r', 'LineWidth', 2);
xlabel('Time (s)'); ylabel('Control');
title('Control Input');
grid on;

% Errors
subplot(3,2,3);
semilogy(time, pos_error_norm, 'b', 'LineWidth', 2); hold on;
semilogy(time, vel_error_norm, 'r', 'LineWidth', 2);
xlabel('Time (s)'); ylabel('Error Norm');
title('Tracking Errors'); legend('Position', 'Velocity');
grid on;

% Cost
subplot(3,2,4);
plot(time, total_cost, 'color', [0.5 0 0.8], 'LineWidth', 2);
xlabel('Time (s)'); ylabel('Cost');
title('Total Cost');
grid on;

% Solver time
subplot(3,2,5);
plot(time, solve_time_ms, 'color', [0.8 0.4 0], 'LineWidth', 2);
xlabel('Time (s)'); ylabel('Solve Time (ms)');
title('Solver Performance');
grid on;

% Phase portrait
subplot(3,2,6);
plot(q1, q2, 'b', 'LineWidth', 2);
hold on;
plot(q1(1), q2(1), 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g');
plot(q1(end), q2(end), 'ro', 'MarkerSize', 8, 'MarkerFaceColor', 'r');
plot(0, 0, 'kx', 'MarkerSize', 10, 'MarkerWidth', 3);
xlabel('q_1'); ylabel('q_2');
title('Phase Portrait'); legend('Trajectory', 'Start', 'End', 'Target');
grid on; axis equal;

% Save summary figure
saveas(gcf, 'nominal_simulation_summary.png');

fprintf('Analysis complete!\n');