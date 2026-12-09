%% Calculate Equilibrium Positions for Model Robustness Testing
% This script calculates equilibrium positions for different parameter variations
% to test controller robustness to model mismatch

%% Clean Start
clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('SIP');


%% === Base SIP Model Setup ===
fprintf('=== CALCULATING EQUILIBRIUM POSITIONS FOR ROBUSTNESS TESTING ===\n');

% Base model configuration (matching your original script)
prop_base.analytical = 1;           % Use analytical derivatives
prop_base.L = 1;                    % Length
prop_base.B = @(X) [0 0 ; 1 X  ; zeros(4, 2)]; % Curvature basis function
prop_base.ndof = 2;                 % Degrees of freedom
prop_base.np = 10;                  % Number of discretization points
prop_base.h = 0.01;                 % Spatial step
prop_base.xi_star = [0;0;0;1;0;0];  % Desired strain

% Initial transformation matrix
prop_base.g_X_init = eye(4);
prop_base.g_X_init(:,1) = [0; 0; 1; 0];
prop_base.g_X_init(:,3) = [-1; 0; 0; 0];

% Base material properties
prop_base.E = 1e6;                  % Young's modulus
prop_base.v = 0.5;                  % Poisson's ratio
prop_base.G = prop_base.E / (2*(1 + prop_base.v));  % Shear modulus

% Base geometry and mass/inertia
prop_base.r = 0.03;
Jy_base = (pi/4)*prop_base.r^4;
Jz_base = Jy_base; Jx_base = Jy_base + Jz_base;
A_base = pi*prop_base.r^2;
prop_base.M_bar = 1e3 * diag([Jx_base, Jy_base, Jz_base, A_base, A_base, A_base]);
prop_base.Sigma = diag([prop_base.G*Jx_base, prop_base.E*Jy_base, prop_base.E*Jz_base, ...
                       A_base*prop_base.E, A_base*prop_base.G, A_base*prop_base.G]);
prop_base.Upsilon = 1e4 * diag([Jx_base, 3*Jy_base, 3*Jz_base, 3*A_base, A_base, A_base]);

% Base system matrices
prop_base.K = computeK(prop_base);
prop_base.D = computeD(prop_base);
prop_base.G_bar = [0; 0; 0; 0; 0; -9.81];  % Gravity vector
prop_base.dist = 0;

%% === Calculate Base Equilibrium ===
fprintf('Calculating base equilibrium position...\n');
q_eq_0 = [8; -11];  % Initial guess (matching your script)
q_eq_base = fsolve(@(q) equilibrium_nonzero_tau(q, 0, prop_base), q_eq_0, ...
                   optimoptions('fsolve', 'Display', 'off'));

fprintf('Base equilibrium: q = [%.6f, %.6f]\n', q_eq_base(1), q_eq_base(2));

% Verify base equilibrium
[points_base,~,~,~,~] = FK(q_eq_base, prop_base);

%% === Define Parameter Variation Cases ===
% Test robustness to: mass density and stiffness (E) variations only
% Error levels: 1%, 2%, 5%, 10%, 15%, 25%, 50%

error_levels = [0.01, 0.02, 0.05, 0.10, 0.15, 0.25, 0.50];  % 1%, 2%, 5%, 10%, 15%, 25%, 50%
variation_types = {'mass_increase', 'mass_decrease', ...
                   'stiffness_increase', 'stiffness_decrease'};

num_errors = length(error_levels);
num_variations = length(variation_types);
total_cases = num_errors * num_variations + 1; % +1 for nominal case

% Initialize storage
equilibrium_data = struct();
equilibrium_data.cases = cell(total_cases, 1);
equilibrium_data.q_eq = zeros(total_cases, 2);
equilibrium_data.descriptions = cell(total_cases, 1);
equilibrium_data.param_changes = cell(total_cases, 1);

% Store nominal case
case_idx = 1;
equilibrium_data.cases{case_idx} = 'nominal';
equilibrium_data.q_eq(case_idx, :) = q_eq_base';
equilibrium_data.descriptions{case_idx} = 'Nominal parameters (no error)';
equilibrium_data.param_changes{case_idx} = struct('type', 'nominal', 'error', 0);

fprintf('\nCalculating equilibrium positions for parameter variations...\n');

%% === Calculate Equilibrium for Each Parameter Variation ===
for var_idx = 1:num_variations
    variation_type = variation_types{var_idx};
    
    for err_idx = 1:num_errors
        error_level = error_levels(err_idx);
        case_idx = case_idx + 1;
        
        % Create modified property structure
        prop_mod = prop_base;
        
        switch variation_type
            case 'mass_increase'
                % Increase mass density by error_level
                mass_factor = 1 + error_level;
                prop_mod.M_bar = prop_base.M_bar * mass_factor;
                param_description = sprintf('Mass +%.0f%%', error_level*100);
                
            case 'mass_decrease' 
                % Decrease mass density by error_level
                mass_factor = 1 - error_level;
                prop_mod.M_bar = prop_base.M_bar * mass_factor;
                param_description = sprintf('Mass -%.0f%%', error_level*100);
                
            case 'stiffness_increase'
                % Increase stiffness (E) by error_level
                stiffness_factor = 1 + error_level;
                prop_mod.E = prop_base.E * stiffness_factor;
                prop_mod.G = prop_mod.E / (2*(1 + prop_mod.v));
                
                % Recalculate Sigma matrix
                Jy_mod = (pi/4)*prop_mod.r^4;
                Jz_mod = Jy_mod; Jx_mod = Jy_mod + Jz_mod;
                A_mod = pi*prop_mod.r^2;
                prop_mod.Sigma = diag([prop_mod.G*Jx_mod, prop_mod.E*Jy_mod, prop_mod.E*Jz_mod, ...
                                      A_mod*prop_mod.E, A_mod*prop_mod.G, A_mod*prop_mod.G]);
                
                % Recalculate system matrices
                prop_mod.K = computeK(prop_mod);
                param_description = sprintf('Stiffness +%.0f%%', error_level*100);
                
            case 'stiffness_decrease'
                % Decrease stiffness (E) by error_level
                stiffness_factor = 1 - error_level;
                prop_mod.E = prop_base.E * stiffness_factor;
                prop_mod.G = prop_mod.E / (2*(1 + prop_mod.v));
                
                % Recalculate Sigma matrix
                Jy_mod = (pi/4)*prop_mod.r^4;
                Jz_mod = Jy_mod; Jx_mod = Jy_mod + Jz_mod;
                A_mod = pi*prop_mod.r^2;
                prop_mod.Sigma = diag([prop_mod.G*Jx_mod, prop_mod.E*Jy_mod, prop_mod.E*Jz_mod, ...
                                      A_mod*prop_mod.E, A_mod*prop_mod.G, A_mod*prop_mod.G]);
                
                % Recalculate system matrices
                prop_mod.K = computeK(prop_mod);
                param_description = sprintf('Stiffness -%.0f%%', error_level*100);
        end
        
        % Calculate equilibrium for modified parameters
        try
            q_eq_mod = fsolve(@(q) equilibrium_nonzero_tau(q, 0, prop_mod), q_eq_base, ...
                             optimoptions('fsolve', 'Display', 'off'));
            
            % Store results
            case_name = sprintf('%s_%.0fpct', strrep(variation_type, '_', ''), error_level*100);
            equilibrium_data.cases{case_idx} = case_name;
            equilibrium_data.q_eq(case_idx, :) = q_eq_mod';
            equilibrium_data.descriptions{case_idx} = param_description;
            equilibrium_data.param_changes{case_idx} = struct('type', variation_type, 'error', error_level);
            
            % Calculate equilibrium change from nominal
            eq_change = norm(q_eq_mod - q_eq_base);
            
            fprintf('Case %2d: %-20s | q_eq = [%8.5f, %8.5f] | Change: %.5f\n', ...
                   case_idx, param_description, q_eq_mod(1), q_eq_mod(2), eq_change);
            
        catch ME
            fprintf('Warning: Failed to find equilibrium for %s: %s\n', param_description, ME.message);
            % Store NaN for failed cases
            equilibrium_data.q_eq(case_idx, :) = [NaN, NaN];
        end
    end
end

%% === Save Equilibrium Data ===
fprintf('\nSaving equilibrium data...\n');

% Save as .mat file for MATLAB
save(data_path(fullfile('mat','equilibrium_positions.mat')), 'equilibrium_data', 'prop_base');

% Save as CSV for C++
csv_data = table();
csv_data.case_id = (1:total_cases)';
csv_data.case_name = equilibrium_data.cases;
csv_data.description = equilibrium_data.descriptions;
csv_data.q1_eq = equilibrium_data.q_eq(:, 1);
csv_data.q2_eq = equilibrium_data.q_eq(:, 2);

% Add parameter variation info
param_types = cell(total_cases, 1);
param_errors = zeros(total_cases, 1);
for i = 1:total_cases
    param_types{i} = equilibrium_data.param_changes{i}.type;
    param_errors(i) = equilibrium_data.param_changes{i}.error;
end
csv_data.param_type = param_types;
csv_data.error_level = param_errors;

writetable(csv_data, data_path('equilibrium_positions.csv'));

%% === Visualization ===
fprintf('Creating visualization of equilibrium positions...\n');

figure('Position', [100, 100, 1400*18, 800*18]);

% Plot 1: All equilibrium positions
subplot(2,3,1);
scatter(equilibrium_data.q_eq(:,1), equilibrium_data.q_eq(:,2), 60, 'filled'); hold on;
plot(q_eq_base(1), q_eq_base(2), 'ro', 'MarkerSize', 12, 'MarkerFaceColor', 'r', 'MarkerEdgeColor', 'k', 'LineWidth', 2);
xlabel('q_1'); ylabel('q_2'); 
title('All Equilibrium Positions');
legend('Parameter variations', 'Nominal', 'Location', 'best');
grid on; 
set(gca,'FontSize',16,'LineWidth',1.2);

% Plot 2: Mass variations
subplot(2,3,2);
mass_indices = contains(equilibrium_data.cases, 'mass');
if any(mass_indices)
    scatter(equilibrium_data.q_eq(mass_indices,1), equilibrium_data.q_eq(mass_indices,2), 60, 'b', 'filled'); hold on;
end
plot(q_eq_base(1), q_eq_base(2), 'ro', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
xlabel('q_1'); ylabel('q_2'); 
title('Mass Variations');
grid on; 
legend('Parameter variations', 'Nominal', 'Location', 'best');

set(gca,'FontSize',16,'LineWidth',1.2);

% Plot 3: Stiffness variations
subplot(2,3,3);
stiffness_indices = contains(equilibrium_data.cases, 'stiffness');
if any(stiffness_indices)
    scatter(equilibrium_data.q_eq(stiffness_indices,1), equilibrium_data.q_eq(stiffness_indices,2), 60, 'g', 'filled'); hold on;
end
plot(q_eq_base(1), q_eq_base(2), 'ro', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
xlabel('q_1'); ylabel('q_2'); 
title('Stiffness Variations');
grid on; 
legend('Parameter variations', 'Nominal', 'Location', 'best');

% Plot 4: Damping variations
% subplot(2,3,4);
% damping_indices = contains(equilibrium_data.cases, 'damping');
% if any(damping_indices)
%     scatter(equilibrium_data.q_eq(damping_indices,1), equilibrium_data.q_eq(damping_indices,2), 60, 'm', 'filled'); hold on;
% end
% plot(q_eq_base(1), q_eq_base(2), 'ro', 'MarkerSize', 10, 'MarkerFaceColor', 'r');
% xlabel('q_1'); ylabel('q_2'); 
% title('Damping Variations');
% grid on; axis equal;
set(gca,'FontSize',16,'LineWidth',1.2);

% Plot 5: Robot shapes for extreme cases
subplot(2,3,[4,5,6]);
% Find most extreme equilibrium positions
eq_distances = sqrt(sum((equilibrium_data.q_eq - q_eq_base').^2, 2));
[~, max_idx] = max(eq_distances);

% Plot nominal robot shape
try
    [points_nominal,~,~,~,~] = FK(q_eq_base, prop_base);
    plot(points_nominal(1, :), points_nominal(3, :), 'r-', 'LineWidth', 4); hold on;
    
    % Plot most extreme case
    if ~isnan(equilibrium_data.q_eq(max_idx, 1))
        [points_extreme,~,~,~,~] = FK(equilibrium_data.q_eq(max_idx, :)', prop_base);
        plot(points_extreme(1, :), points_extreme(3, :), 'b--', 'LineWidth', 3);
    end
    
    xlabel('x (m)'); ylabel('z (m)'); 
    title('Robot Shapes: Nominal vs Most Extreme Case');
    legend('Nominal', sprintf('Most Extreme (%s)', equilibrium_data.descriptions{max_idx}), 'Location', 'best');
    axis equal; grid on;
catch
    text(0, 0.5, 'FK function not available', 'HorizontalAlignment', 'center');
    title('Robot Shapes (FK not available)');
end

sgtitle('Equilibrium Position Analysis for Model Robustness Testing', 'FontSize', 22, 'FontWeight', 'bold');

set(gca,'FontSize',20,'LineWidth',1.2);
saveas(gcf, results_path('plots','equilibrium_positions_analysis.png'));

%% === Summary Statistics ===
fprintf('\n');
fprintf('=========================================================================\n');
fprintf('                    EQUILIBRIUM POSITION ANALYSIS                       \n');
fprintf('=========================================================================\n');
fprintf('Total cases calculated: %d\n', total_cases);
fprintf('Base equilibrium: q = [%.6f, %.6f]\n', q_eq_base(1), q_eq_base(2));

% Calculate statistics
valid_indices = ~isnan(equilibrium_data.q_eq(:,1));
eq_distances = sqrt(sum((equilibrium_data.q_eq(valid_indices,:) - q_eq_base').^2, 2));

fprintf('Maximum equilibrium deviation: %.6f\n', max(eq_distances));
fprintf('Average equilibrium deviation: %.6f\n', mean(eq_distances));
fprintf('Standard deviation of deviations: %.6f\n', std(eq_distances));

% Find most sensitive parameter
[max_dev, max_dev_idx] = max(eq_distances);
valid_cases = find(valid_indices);
most_sensitive_case = valid_cases(max_dev_idx);

fprintf('Most sensitive parameter: %s (deviation: %.6f)\n', ...
        equilibrium_data.descriptions{most_sensitive_case}, max_dev);

fprintf('=========================================================================\n');
fprintf('Data saved to:\n');
fprintf('  - equilibrium_positions.mat (MATLAB format)\n');
fprintf('  - equilibrium_positions.csv (C++ format)\n');
fprintf('  - equilibrium_positions_analysis.png (visualization)\n');
fprintf('=========================================================================\n');