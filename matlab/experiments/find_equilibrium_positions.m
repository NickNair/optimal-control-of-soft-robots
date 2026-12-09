%% Find Equilibrium Positions for Different NDOF Values
% This script computes equilibrium positions for ndof = 1,2,3,4,5
% using Legendre polynomial basis functions for the soft robot model

clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('SIP');


fprintf('=== EQUILIBRIUM POSITION FINDER ===\n');

%% Physical Parameters (matching C++ implementation)
% These parameters match the soft_link_fddp copy.cpp file
np = 10;           % Number of discretization points
mass_density = 1e3; % kg/m³
radius = 0.03;     % m
E = 1e6;           % Young's modulus (Pa)
damping = 1e4;     % Damping coefficient
L = 1.0;           % Length of the link

% Material properties
nu = 0.5;          % Poisson's ratio  
G = E / (2*(1 + nu)); % Shear modulus

% Cross-sectional properties
r = radius;
Jy_prop = (pi/4)*r^4;
Jz_prop = Jy_prop; 
Jx_prop = Jy_prop + Jz_prop;
A_prop = pi*r^2;

% Material matrices (matching C++ prop structure)
M_bar = 1e3 * diag([Jx_prop, Jy_prop, Jz_prop, A_prop, A_prop, A_prop]);
Sigma = diag([G*Jx_prop, E*Jy_prop, E*Jz_prop, A_prop*E, A_prop*G, A_prop*G]);
Upsilon = 1e4 * diag([Jx_prop, 3*Jy_prop, 3*Jz_prop, 3*A_prop, A_prop, A_prop]);

% Initial configuration
g_init = eye(4);
g_init(:,1) = [0; 0; 1; 0];
g_init(:,3) = [-1; 0; 0; 0];

% Target configuration
xi_star = [0; 0; 0; 1; 0; 0];

fprintf('Physical parameters initialized\n');

%% Legendre Polynomial Basis Functions
% Define Legendre polynomial functions for different orders
legendre_funcs = {
    @(x) 1,                                                    % n=0: P0(x) = 1
    @(x) 2*x - 1,                                             % n=1: P1(x) = 2x-1
    @(x) 6*x.^2 - 6*x + 1,                                    % n=2: P2(x) = 6x²-6x+1
    @(x) 20*x.^3 - 30*x.^2 + 12*x - 1,                       % n=3: P3(x) = 20x³-30x²+12x-1
    @(x) 70*x.^4 - 140*x.^3 + 90*x.^2 - 20*x + 1             % n=4: P4(x) = 70x⁴-140x³+90x²-20x+1
};

%% Function to compute B matrix for given ndof
compute_B = @(X, ndof_val) compute_B_matrix(X, ndof_val, legendre_funcs);

%% Function to compute soft robot dynamics
function xdot = soft_robot_dynamics(q, qdot, ndof_val, g_init, xi_star, M_bar, Sigma, Upsilon, np, legendre_funcs)
    % This function computes the dynamics of the soft robot
    % Returns xdot = [qdot; qddot] for equilibrium finding
    
    % Compute current configuration using forward kinematics
    ds = 1.0 / np;  % Arc length step
    
    % Initialize configuration
    g = g_init;
    xi = zeros(6, 1);
    
    % Compute strain and curvature along the length
    total_strain_energy = 0;
    total_kinetic_energy = 0;
    
    for i = 1:np
        s = (i-1) * ds;  % Current arc length parameter
        
        % Compute B matrix at current point
        B = compute_B_matrix(s, ndof_val, legendre_funcs);
        
        % Compute local strain
        xi_local = B * q;
        xi_star_local = xi_star;
        
        % Strain relative to reference
        strain = xi_local - xi_star_local;
        
        % Strain energy density
        strain_energy_density = 0.5 * strain' * Sigma * strain;
        total_strain_energy = total_strain_energy + strain_energy_density * ds;
        
        % Kinetic energy density  
        xi_dot = B * qdot;
        kinetic_energy_density = 0.5 * xi_dot' * M_bar * xi_dot;
        total_kinetic_energy = total_kinetic_energy + kinetic_energy_density * ds;
    end
    
    % Compute generalized forces using Lagrangian mechanics
    % This is a simplified model - in practice would need full Cosserat rod equations
    
    % Compute stiffness matrix K and mass matrix M
    K = zeros(ndof_val, ndof_val);
    M = zeros(ndof_val, ndof_val);
    
    for i = 1:np
        s = (i-1) * ds;
        B = compute_B_matrix(s, ndof_val, legendre_funcs);
        
        % Add contributions to global matrices
        K = K + B' * Sigma * B * ds;
        M = M + B' * M_bar * B * ds;
    end
    
    % Add damping matrix
    C = damping * eye(ndof_val);
    
    % Equations of motion: M*qddot + C*qdot + K*q = 0 (for equilibrium)
    qddot = -M \ (C * qdot + K * q);
    
    % Return state derivative
    xdot = [qdot; qddot];
end

%% Main equilibrium finding loop
ndof_values = [1, 2, 3, 4, 5];
equilibrium_positions = cell(length(ndof_values), 1);
equilibrium_info = [];

fprintf('\nFinding equilibrium positions...\n');

for idx = 1:length(ndof_values)
    ndof = ndof_values(idx);
    fprintf('\n--- NDOF = %d ---\n', ndof);
    
    % Initial guess for equilibrium (small perturbation from zero)
    q0_guess = 0.1 * randn(ndof, 1);  % Small random initial guess
    x0_guess = [q0_guess; zeros(ndof, 1)];  % [q; qdot] with zero velocities
    
    fprintf('Initial guess: q = [%s]\n', num2str(q0_guess', '%.4f '));
    
    % Define equilibrium condition function
    % At equilibrium: qdot = 0 and qddot = 0
    equilibrium_func = @(x) find_equilibrium_condition(x, ndof, g_init, xi_star, M_bar, Sigma, Upsilon, np, legendre_funcs);
    
    % Solve for equilibrium using fsolve
    options = optimoptions('fsolve', 'Display', 'iter', 'TolFun', 1e-12, 'TolX', 1e-12, 'MaxIterations', 1000);
    
    try
        [x_eq, fval, exitflag, output] = fsolve(equilibrium_func, x0_guess, options);
        
        if exitflag > 0
            q_eq = x_eq(1:ndof);
            qdot_eq = x_eq(ndof+1:2*ndof);
            
            fprintf('Equilibrium found!\n');
            fprintf('q_equilibrium = [%s]\n', num2str(q_eq', '%.6f '));
            fprintf('qdot_equilibrium = [%s]\n', num2str(qdot_eq', '%.6f '));
            fprintf('Residual norm: %.2e\n', norm(fval));
            fprintf('Function evaluations: %d\n', output.funcCount);
            
            % Store results
            equilibrium_positions{idx} = q_eq;
            
            % Compute potential energy at equilibrium
            potential_energy = compute_potential_energy(q_eq, ndof, g_init, xi_star, M_bar, Sigma, Upsilon, np, legendre_funcs);
            
            equilibrium_info = [equilibrium_info; struct(...
                'ndof', ndof, ...
                'q_equilibrium', q_eq', ...
                'potential_energy', potential_energy, ...
                'residual_norm', norm(fval), ...
                'func_evaluations', output.funcCount)];
                
        else
            fprintf('Failed to find equilibrium (exitflag = %d)\n', exitflag);
            equilibrium_positions{idx} = [];
            
            equilibrium_info = [equilibrium_info; struct(...
                'ndof', ndof, ...
                'q_equilibrium', [], ...
                'potential_energy', NaN, ...
                'residual_norm', NaN, ...
                'func_evaluations', output.funcCount)];
        end
        
    catch ME
        fprintf('Error finding equilibrium: %s\n', ME.message);
        equilibrium_positions{idx} = [];
        
        equilibrium_info = [equilibrium_info; struct(...
            'ndof', ndof, ...
            'q_equilibrium', [], ...
            'potential_energy', NaN, ...
            'residual_norm', NaN, ...
            'func_evaluations', 0)];
    end
end

%% Save results to files
fprintf('\n=== SAVING RESULTS ===\n');

% Save equilibrium positions as .mat file
save(data_path(fullfile('mat','equilibrium_positions.mat')), 'equilibrium_positions', 'equilibrium_info', 'ndof_values');
fprintf('Saved equilibrium_positions.mat\n');

% Save as CSV file for C++ usage
csv_filename = data_path('equilibrium_positions.csv');
fid = fopen(csv_filename, 'w');
fprintf(fid, 'ndof,');

% Write header with maximum number of DOFs
max_dof = max(ndof_values);
for i = 1:max_dof
    if i < max_dof
        fprintf(fid, 'q%d,', i);
    else
        fprintf(fid, 'q%d', i);
    end
end
fprintf(fid, '\n');

% Write data
for idx = 1:length(ndof_values)
    ndof = ndof_values(idx);
    fprintf(fid, '%d,', ndof);
    
    if ~isempty(equilibrium_positions{idx})
        q_eq = equilibrium_positions{idx};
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
        % Fill with zeros if equilibrium not found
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
fprintf('Saved %s\n', csv_filename);

%% Display summary
fprintf('\n=== EQUILIBRIUM SUMMARY ===\n');
fprintf('%-6s %-40s %-15s %-12s\n', 'NDOF', 'Equilibrium Position', 'Potential E.', 'Residual');
fprintf('%s\n', repmat('-', 1, 75));

for idx = 1:length(equilibrium_info)
    info = equilibrium_info(idx);
    
    if ~isempty(info.q_equilibrium)
        q_str = sprintf('[%s]', num2str(info.q_equilibrium, '%.3f '));
        fprintf('%-6d %-40s %-15.6e %-12.2e\n', ...
            info.ndof, q_str, info.potential_energy, info.residual_norm);
    else
        fprintf('%-6d %-40s %-15s %-12s\n', ...
            info.ndof, 'NOT FOUND', 'N/A', 'N/A');
    end
end

%% Visualization
fprintf('\n=== CREATING VISUALIZATION ===\n');

figure('Position', [100, 100, 1400, 800]);

% Plot 1: Equilibrium positions
subplot(2, 3, 1);
hold on;
colors = lines(length(ndof_values));

for idx = 1:length(ndof_values)
    if ~isempty(equilibrium_positions{idx})
        ndof = ndof_values(idx);
        q_eq = equilibrium_positions{idx};
        
        bar_x = (1:ndof) + (idx-1)*0.15;
        bar(bar_x, q_eq, 0.15, 'FaceColor', colors(idx, :), 'DisplayName', sprintf('NDOF=%d', ndof));
    end
end

xlabel('DOF Index');
ylabel('Equilibrium Value');
title('Equilibrium Positions by NDOF');
legend('Location', 'best');
grid on;
hold off;

% Plot 2: Potential energy comparison
subplot(2, 3, 2);
valid_idx = ~isnan([equilibrium_info.potential_energy]);
if any(valid_idx)
    bar([equilibrium_info(valid_idx).ndof], [equilibrium_info(valid_idx).potential_energy], ...
        'FaceColor', 'flat', 'CData', colors(valid_idx, :));
end
xlabel('NDOF');
ylabel('Potential Energy');
title('Potential Energy at Equilibrium');
grid on;

% Plot 3: Convergence metrics
subplot(2, 3, 3);
valid_idx = ~isnan([equilibrium_info.residual_norm]);
if any(valid_idx)
    semilogy([equilibrium_info(valid_idx).ndof], [equilibrium_info(valid_idx).residual_norm], 'o-', 'LineWidth', 2, 'MarkerSize', 8);
end
xlabel('NDOF');
ylabel('Residual Norm');
title('Convergence Quality');
grid on;

% Plot 4-6: Robot shape visualization for each successful case
subplot_idx = 4;
for idx = 1:min(3, length(ndof_values))  % Show first 3 cases
    if ~isempty(equilibrium_positions{idx})
        subplot(2, 3, subplot_idx);
        ndof = ndof_values(idx);
        q_eq = equilibrium_positions{idx};
        
        % Compute robot shape
        s_vals = linspace(0, 1, 50);
        positions = zeros(3, length(s_vals));
        
        for i = 1:length(s_vals)
            s = s_vals(i);
            B = compute_B_matrix(s, ndof, legendre_funcs);
            xi_local = B * q_eq;
            
            % Simple integration for visualization (approximate)
            positions(1, i) = s;  % X position (arc length)
            positions(2, i) = sum(xi_local(1:min(2, length(xi_local)))) * s;  % Y position (approximate)
            positions(3, i) = s * xi_local(end);  % Z position (approximate)
        end
        
        plot3(positions(1, :), positions(2, :), positions(3, :), 'LineWidth', 3, 'Color', colors(idx, :));
        xlabel('X'); ylabel('Y'); zlabel('Z');
        title(sprintf('Robot Shape (NDOF=%d)', ndof));
        grid on;
        axis equal;
        
        subplot_idx = subplot_idx + 1;
    end
end

sgtitle('Soft Robot Equilibrium Analysis', 'FontSize', 16, 'FontWeight', 'bold');
saveas(gcf, results_path('plots','equilibrium_analysis.png'));
fprintf('Saved equilibrium_analysis.png\n');

fprintf('\n=== EQUILIBRIUM ANALYSIS COMPLETED ===\n');
fprintf('Results saved in:\n');
fprintf('  - equilibrium_positions.mat (MATLAB data)\n');
fprintf('  - equilibrium_positions.csv (C++ compatible)\n');  
fprintf('  - equilibrium_analysis.png (visualization)\n');
fprintf('=============================================\n');

%% Helper Functions
function B = compute_B_matrix(X, ndof_val, legendre_funcs)
    % Compute B matrix using Legendre polynomial basis
    B = zeros(6, ndof_val);
    
    % Only populate row 2 (index 1) for bending about y-axis
    for i = 1:ndof_val
        if i <= length(legendre_funcs)
            B(2, i) = legendre_funcs{i}(X);  % Legendre polynomial
        end
    end
end

function residual = find_equilibrium_condition(x, ndof, g_init, xi_star, M_bar, Sigma, Upsilon, np, legendre_funcs)
    % Extract positions and velocities
    q = x(1:ndof);
    qdot = x(ndof+1:2*ndof);
    
    % At equilibrium: qdot = 0 and qddot = 0
    % This means the system is in a static configuration
    
    % Compute static equilibrium condition
    ds = 1.0 / np;
    
    % Compute stiffness matrix K
    K = zeros(ndof, ndof);
    
    for i = 1:np
        s = (i-1) * ds;
        B = compute_B_matrix(s, ndof, legendre_funcs);
        
        % Add contributions to stiffness matrix
        K = K + B' * Sigma * B * ds;
    end
    
    % Static equilibrium condition: K*q = 0 (no external forces)
    static_residual = K * q;
    
    % Dynamic equilibrium condition: qdot = 0
    velocity_residual = qdot;
    
    % Combined residual
    residual = [static_residual; velocity_residual];
end

function potential_energy = compute_potential_energy(q, ndof, g_init, xi_star, M_bar, Sigma, Upsilon, np, legendre_funcs)
    % Compute potential energy of the configuration
    ds = 1.0 / np;
    potential_energy = 0;
    
    for i = 1:np
        s = (i-1) * ds;
        B = compute_B_matrix(s, ndof, legendre_funcs);
        
        % Compute local strain
        xi_local = B * q;
        
        % Strain relative to reference
        strain = xi_local - xi_star;
        
        % Add strain energy contribution
        strain_energy_density = 0.5 * strain' * Sigma * strain;
        potential_energy = potential_energy + strain_energy_density * ds;
    end
end