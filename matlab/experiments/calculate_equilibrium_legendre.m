%% Calculate Equilibrium Positions for Different NDOF with Legendre Basis
% This script calculates equilibrium positions for ndof = 1,2,3,4,5
% using the existing SIP model functions with Legendre polynomial basis

%% Clean Start
clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('SIP');


fprintf('=== CALCULATING EQUILIBRIUM POSITIONS WITH LEGENDRE BASIS ===\n');

%% === Define NDOF Cases and Legendre Basis Functions ===
ndof_values = [2, 3, 4, 5];

% Define basis functions: polynomial for NDOF 2-4, Legendre for NDOF=5
basis_functions = {
    @(X) [0 0 ; 1 X ; zeros(4, 2)],                                                      % NDOF=2: polynomial [1, X]
    @(X) [0 0 0 ; 1 X X^2 ; zeros(4, 3)],                                               % NDOF=3: polynomial [1, X, X²]
    @(X) [0 0 0 0 ; 1 X X^2 X^3 ; zeros(4, 4)],                                        % NDOF=4: polynomial [1, X, X², X³]
    @(X) [0 0 0 0 0 ; 1 (2*X-1) (6*X^2-6*X+1) (20*X^3-30*X^2+12*X-1) (70*X^4-140*X^3+90*X^2-20*X+1) ; zeros(4, 5)]  % NDOF=5: Legendre [P0, P1, P2, P3, P4]
};

fprintf('Basis functions defined for NDOF = [%s]\n', num2str(ndof_values));
fprintf('  NDOF 2-4: Polynomial basis [1, X, X², X³]\n');
fprintf('  NDOF 5: Legendre polynomial basis [P0, P1, P2, P3, P4]\n');

%% === Base Model Properties (Common for All NDOF) ===
prop_base.analytical = 1;           % Use analytical derivatives
prop_base.L = 1;                    % Length
prop_base.np = 10;                  % Number of discretization points
prop_base.h = 0.01;                 % Spatial step
prop_base.xi_star = [0;0;0;1;0;0];  % Desired strain

% Initial transformation matrix
prop_base.g_X_init = eye(4);
prop_base.g_X_init(:,1) = [0; 0; 1; 0];
prop_base.g_X_init(:,3) = [-1; 0; 0; 0];

% Material properties
prop_base.E = 1e6;                  % Young's modulus
prop_base.v = 0.5;                  % Poisson's ratio
prop_base.G = prop_base.E / (2*(1 + prop_base.v));  % Shear modulus

% Geometry and mass/inertia
prop_base.r = 0.03;
Jy_base = (pi/4)*prop_base.r^4;
Jz_base = Jy_base; Jx_base = Jy_base + Jz_base;
A_base = pi*prop_base.r^2;
prop_base.M_bar = 1e3 * diag([Jx_base, Jy_base, Jz_base, A_base, A_base, A_base]);
prop_base.Sigma = diag([prop_base.G*Jx_base, prop_base.E*Jy_base, prop_base.E*Jz_base, ...
                       A_base*prop_base.E, A_base*prop_base.G, A_base*prop_base.G]);
prop_base.Upsilon = 1e4 * diag([Jx_base, 3*Jy_base, 3*Jz_base, 3*A_base, A_base, A_base]);

% System parameters
prop_base.G_bar = [0; 0; 0; 0; 0; -9.81];  % Gravity vector
prop_base.dist = 0;

fprintf('Base model properties initialized\n');

%% === Calculate Equilibrium for Each NDOF ===
num_cases = length(ndof_values);

% Initialize storage
equilibrium_data = struct();
equilibrium_data.ndof_values = ndof_values;
equilibrium_data.cases = cell(num_cases, 1);
equilibrium_data.q_eq = cell(num_cases, 1);
equilibrium_data.descriptions = cell(num_cases, 1);
equilibrium_data.properties = cell(num_cases, 1);
equilibrium_data.converged = false(num_cases, 1);
equilibrium_data.residual_norms = zeros(num_cases, 1);
equilibrium_data.func_evaluations = zeros(num_cases, 1);

fprintf('\nCalculating equilibrium positions for different NDOF values...\n');

for idx = 1:num_cases
    ndof = ndof_values(idx);
    fprintf('\n--- NDOF = %d ---\n', ndof);
    
    % Create property structure for this NDOF
    prop_ndof = prop_base;
    prop_ndof.ndof = ndof;
    prop_ndof.B = basis_functions{idx};  % Set basis function (polynomial for 1-4, Legendre for 5)
    
    % Compute system matrices using existing functions
    try
        prop_ndof.K = computeK(prop_ndof);
        prop_ndof.D = computeD(prop_ndof);
        fprintf('System matrices computed successfully\n');
    catch ME
        fprintf('Error computing system matrices: %s\n', ME.message);
        % Store failed result
        equilibrium_data.cases{idx} = sprintf('ndof_%d_failed', ndof);
        equilibrium_data.q_eq{idx} = [];
        equilibrium_data.descriptions{idx} = sprintf('NDOF=%d (Matrix computation failed)', ndof);
        equilibrium_data.properties{idx} = [];
        equilibrium_data.converged(idx) = false;
        continue;
    end
    
    % Initial guess based on known equilibrium patterns
    if ndof == 2  
        q0_guess = [8.0; -11.0];                             % Known 2-DOF equilibrium pattern
    elseif ndof == 3
        q0_guess = [12.0; -33.0; 22.0];                      % Extrapolated pattern
    elseif ndof == 4
        q0_guess = [13.0; -47.0; 55.0; -22.0];              % Higher-order pattern
    elseif ndof == 5
        q0_guess = [3.0; -6.0; 4.0; -1.0; -0.3];           % Known 5-DOF pattern
    else
        q0_guess = zeros(ndof, 1);                           % Zero guess for others
    end
    
    fprintf('Initial guess: q = [%s]\n', num2str(q0_guess', '%.3f '));
    
    % Calculate equilibrium using existing equilibrium_nonzero_tau function
    try
        [q_eq, fval, exitflag, output] = fsolve(@(q) equilibrium_nonzero_tau(q, 0, prop_ndof), q0_guess, ...
                                               optimoptions('fsolve', 'Display', 'off', 'TolFun', 1e-12, 'TolX', 1e-12));
        
        if exitflag > 0
            fprintf('Equilibrium found!\n');
            fprintf('q_equilibrium = [%s]\n', num2str(q_eq', '%.6f '));
            fprintf('Residual norm: %.2e\n', norm(fval));
            fprintf('Function evaluations: %d\n', output.funcCount);
            
            % Verify equilibrium by computing forward kinematics
            try
                [points, ~, ~, ~, ~] = FK(q_eq, prop_ndof);
                fprintf('Forward kinematics computed successfully\n');
                fk_available = true;
            catch
                fprintf('Forward kinematics not available\n');
                fk_available = false;
            end
            
            % Store successful result
            equilibrium_data.cases{idx} = sprintf('ndof_%d_success', ndof);
            equilibrium_data.q_eq{idx} = q_eq;
            equilibrium_data.descriptions{idx} = sprintf('NDOF=%d (SUCCESS)', ndof);
            equilibrium_data.properties{idx} = prop_ndof;
            equilibrium_data.converged(idx) = true;
            equilibrium_data.residual_norms(idx) = norm(fval);
            equilibrium_data.func_evaluations(idx) = output.funcCount;
            
        else
            fprintf('Failed to find equilibrium (exitflag = %d)\n', exitflag);
            % Store failed result
            equilibrium_data.cases{idx} = sprintf('ndof_%d_failed', ndof);
            equilibrium_data.q_eq{idx} = [];
            equilibrium_data.descriptions{idx} = sprintf('NDOF=%d (CONVERGENCE FAILED)', ndof);
            equilibrium_data.properties{idx} = prop_ndof;
            equilibrium_data.converged(idx) = false;
            equilibrium_data.residual_norms(idx) = NaN;
            equilibrium_data.func_evaluations(idx) = output.funcCount;
        end
        
    catch ME
        fprintf('Error finding equilibrium: %s\n', ME.message);
        % Store error result
        equilibrium_data.cases{idx} = sprintf('ndof_%d_error', ndof);
        equilibrium_data.q_eq{idx} = [];
        equilibrium_data.descriptions{idx} = sprintf('NDOF=%d (ERROR: %s)', ndof, ME.message);
        equilibrium_data.properties{idx} = prop_ndof;
        equilibrium_data.converged(idx) = false;
        equilibrium_data.residual_norms(idx) = NaN;
        equilibrium_data.func_evaluations(idx) = 0;
    end
end

%% === Save Results ===
fprintf('\n=== SAVING RESULTS ===\n');

% Save as .mat file for MATLAB
save(data_path(fullfile('mat','equilibrium_positions_legendre.mat')), 'equilibrium_data', 'prop_base', 'basis_functions');
fprintf('Saved: equilibrium_positions_legendre.mat\n');

% Save as CSV file for C++ usage
csv_filename = data_path('equilibrium_positions_legendre.csv');
fid = fopen(csv_filename, 'w');

% Write header
max_dof = max(ndof_values);
fprintf(fid, 'ndof,converged,');
for i = 1:max_dof
    if i < max_dof
        fprintf(fid, 'q%d,', i);
    else
        fprintf(fid, 'q%d', i);
    end
end
fprintf(fid, '\n');

% Write data
for idx = 1:num_cases
    ndof = ndof_values(idx);
    fprintf(fid, '%d,%d,', ndof, equilibrium_data.converged(idx));
    
    if equilibrium_data.converged(idx) && ~isempty(equilibrium_data.q_eq{idx})
        q_eq = equilibrium_data.q_eq{idx};
        for i = 1:max_dof
            if i <= length(q_eq)
                if i < max_dof
                    fprintf(fid, '%.8f,', q_eq(i));
                else
                    fprintf(fid, '%.8f', q_eq(i));
                end
            else
                if i < max_dof
                    fprintf(fid, '0.0,');
                else
                    fprintf(fid, '0.0');
                end
            end
        end
    else
        % Fill with zeros for failed cases
        for i = 1:max_dof
            if i < max_dof
                fprintf(fid, '0.0,');
            else
                fprintf(fid, '0.0');
            end
        end
    end
    fprintf(fid, '\n');
end
fclose(fid);
fprintf('Saved: %s\n', csv_filename);

%% === Visualization ===
fprintf('\n=== CREATING VISUALIZATION ===\n');

figure('Position', [100, 100, 1600, 1200]);

% Colors for different NDOF values
colors = [
    0.8, 0.4, 0.2;  % Orange - NDOF=2  
    0.4, 0.8, 0.4;  % Green - NDOF=3
    0.8, 0.2, 0.6;  % Pink - NDOF=4
    0.6, 0.4, 0.8;  % Purple - NDOF=5
];

successful_cases = equilibrium_data.converged;
successful_indices = find(successful_cases);

% Plot 1: Equilibrium coefficients
subplot(2, 3, 1);
if any(successful_cases)
    hold on;
    legend_entries = {};
    
    for i = 1:length(successful_indices)
        idx = successful_indices(i);
        ndof = ndof_values(idx);
        q_eq = equilibrium_data.q_eq{idx};
        
        bar_x = (1:ndof) + (i-1)*0.15;
        bar(bar_x, q_eq, 0.15, 'FaceColor', colors(idx, :));
        legend_entries{end+1} = sprintf('NDOF=%d', ndof);
    end
    
    xlabel('Coefficient Index');
    ylabel('Equilibrium Value');
    title('Basis Coefficients at Equilibrium');
    legend(legend_entries, 'Location', 'best');
    grid on;
    hold off;
end

% Plot 2: Convergence quality
subplot(2, 3, 2);
if any(successful_cases)
    semilogy(ndof_values(successful_cases), equilibrium_data.residual_norms(successful_cases), ...
            'o-', 'LineWidth', 2, 'MarkerSize', 8);
    yline(1e-10, 'r--', 'Target Tolerance', 'LineWidth', 2);
end
xlabel('NDOF');
ylabel('Residual Norm');
title('Convergence Quality');
grid on;

% Plot 3: Function evaluations
subplot(2, 3, 3);
if any(successful_cases)
    bar(ndof_values(successful_cases), equilibrium_data.func_evaluations(successful_cases), ...
        'FaceColor', 'flat', 'CData', colors(successful_cases, :));
end
xlabel('NDOF');
ylabel('Function Evaluations');
title('Computational Cost');
grid on;

% Plot 4: Success rate
subplot(2, 3, 4);
success_rate = double(equilibrium_data.converged) * 100;
bar(ndof_values, success_rate, 'FaceColor', 'flat', 'CData', colors);

% Add success/failure labels
for idx = 1:num_cases
    if equilibrium_data.converged(idx)
        text(ndof_values(idx), 50, 'SUCCESS', 'HorizontalAlignment', 'center', ...
             'FontWeight', 'bold', 'Color', 'green', 'FontSize', 10);
    else
        text(ndof_values(idx), 50, 'FAILED', 'HorizontalAlignment', 'center', ...
             'FontWeight', 'bold', 'Color', 'red', 'FontSize', 10);
    end
end

xlabel('NDOF');
ylabel('Success Rate (%)');
title('Equilibrium Finding Success');
ylim([0, 120]);
grid on;

% Plot 5: Robot shapes (if FK function is available)
subplot(2, 3, [5, 6]);
if any(successful_cases)
    hold on;
    legend_entries = {};
    
    for i = 1:min(3, length(successful_indices))  % Show first 3 successful cases
        idx = successful_indices(i);
        ndof = ndof_values(idx);
        q_eq = equilibrium_data.q_eq{idx};
        prop_ndof = equilibrium_data.properties{idx};
        
        try
            [points, ~, ~, ~, ~] = FK(q_eq, prop_ndof);
            plot(points(1, :), points(3, :), 'LineWidth', 3, 'Color', colors(idx, :));
            legend_entries{end+1} = sprintf('NDOF=%d', ndof);
        catch
            % FK not available, skip plotting
        end
    end
    
    if ~isempty(legend_entries)
        xlabel('X Position (m)');
        ylabel('Z Position (m)');
        title('Robot Shapes at Equilibrium');
        legend(legend_entries, 'Location', 'best');
        axis equal;
        grid on;
    else
        text(0.5, 0.5, 'FK function not available', 'HorizontalAlignment', 'center');
        title('Robot Shapes (FK not available)');
    end
    hold off;
else
    text(0.5, 0.5, 'No successful equilibrium solutions', 'HorizontalAlignment', 'center');
    title('Robot Shapes (No Solutions)');
end

sgtitle('Mixed Basis Equilibrium Analysis (Polynomial 2-4, Legendre 5)', 'FontSize', 16, 'FontWeight', 'bold');
saveas(gcf, results_path('plots','equilibrium_legendre_analysis.png'));
fprintf('Saved: equilibrium_legendre_analysis.png\n');

%% === Summary Report ===
fprintf('\n');
fprintf('=========================================================================\n');
fprintf('                    MIXED BASIS EQUILIBRIUM ANALYSIS                    \n');
fprintf('=========================================================================\n');

fprintf('%-6s %-10s %-40s %-12s %-10s\n', 'NDOF', 'Status', 'Equilibrium Position', 'Residual', 'Func Evals');
fprintf('%s\n', repmat('-', 1, 85));

for idx = 1:num_cases
    ndof = ndof_values(idx);
    
    if equilibrium_data.converged(idx)
        q_eq = equilibrium_data.q_eq{idx};
        q_str = sprintf('[%s]', num2str(q_eq', '%.3f '));
        status_str = 'SUCCESS';
        residual_str = sprintf('%.2e', equilibrium_data.residual_norms(idx));
        func_eval_str = sprintf('%d', equilibrium_data.func_evaluations(idx));
    else
        q_str = 'NOT FOUND';
        status_str = 'FAILED';
        residual_str = 'N/A';
        func_eval_str = sprintf('%d', equilibrium_data.func_evaluations(idx));
    end
    
    fprintf('%-6d %-10s %-40s %-12s %-10s\n', ...
           ndof, status_str, q_str, residual_str, func_eval_str);
end

fprintf('\nSUMMARY STATISTICS:\n');
fprintf('  Successful cases: %d/%d\n', sum(equilibrium_data.converged), num_cases);
if any(equilibrium_data.converged)
    fprintf('  Average residual norm: %.2e\n', mean(equilibrium_data.residual_norms(equilibrium_data.converged)));
    fprintf('  Average function evaluations: %.0f\n', mean(equilibrium_data.func_evaluations(equilibrium_data.converged)));
end

fprintf('=========================================================================\n');
fprintf('Files generated:\n');
fprintf('  - equilibrium_positions_legendre.mat (MATLAB data)\n');
fprintf('  - equilibrium_positions_legendre.csv (C++ compatible)\n');
fprintf('  - equilibrium_legendre_analysis.png (analysis plots)\n');
fprintf('=========================================================================\n');