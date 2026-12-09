% Define parameter grid
clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('SIP');



% Model configuration
prop.analytical = 1;           % Use analytical derivatives

% Model properties
prop.L = 1;                    % Length

prop.B = @(X) [0 0; 1 X; zeros(4, 2)]; % Curvature basis function
prop.ndof = 2;                 % Degrees of freedom
prop.np = 10;                  % Number of discretization points
prop.h = 0.01;                 % Spatial step
prop.xi_star = [0;0;0;1;0;0];  % Desired strain

% Initial transformation matrix
prop.g_X_init = eye(4);
prop.g_X_init(:,1) = [0; 0; 1; 0];
prop.g_X_init(:,3) = [-1; 0; 0; 0];

% Geometry and mass/inertia
prop.r = 0.05;
Jy = (pi/4)*prop.r^4;
Jz = Jy; Jx = Jy + Jz;
A = pi*prop.r^2;
prop.G_bar = [0; 0; 0; 0; 0; -9.81];

m_vals = linspace(1, 9, 9);
inv_k_vals = logspace(log10(0.1), log10(100), 20);  % 1/k from 0.1 to 100
k_vals = 1 ./ inv_k_vals;
load(data_path(fullfile('mat','success_PFL.mat')));
load(data_path(fullfile('mat','success_DDP.mat')));
success_combined = ...
    (success_collocated) + ...
    (success_noncollocated) + ...
    (success_DDP);
[M, N] = size(success_combined);
Z_combined = zeros(M,N);
m_step=1;
n_step=1;
for i = 1:M
    for j = 1:N
        if success_combined(i,j) <0
            val = 1;
        elseif success_combined(i,j) ==3
            val = 2;
        elseif success_combined(i,j) ==2
            val = 3;
        elseif success_combined(i,j) ==1
            val = 4;
        elseif success_combined(i,j) == 0
            val = 5;
        end
        % Do something with val
        Z_combined(i,j) = val;
    end
end

Z_combined= Z_combined';
% === Plot ===
figure('Position', [100, 100, 1600, 1200]);
subplot(1,100,[ 7:93])
pcolor(m_vals, log10(inv_k_vals), Z_combined);

set(gca, 'YDir', 'normal');
yticks(log10(inv_k_vals));
yticklabels(arrayfun(@(x) sprintf('%.2f', x), inv_k_vals, 'UniformOutput', false));
xlabel('Mass (m)');
ylabel('(1 / Stiffness)');
axis tight;
grid off;


% === Define color map (8 unique combinations) ===
map = [
    0.6 1   0.6;   % 1: Open-loop stable (Yellow)
    0.4 0.9   0.4;   % 2: Collocated PFL (Light green)
    0.2 0.8 0.2;   % 3: Non-Collocated PFL (Medium green)
    0.1 0.7 0.1    % 4: DDP only (Dark green)
    1   0.3 0.3;   % 0: Fail (Red)

];

colormap(map);
colorbar('Ticks', 1:5, 'TickLabels', {
    "Open-Loop Stable", ...
    'PFL Collocated', ...
    'PFL Non-Collocated', ...
    'DDP',...
    'Fail'

},'FontSize',18);

hold on;
% Compute k_min and k22_min over mass sweep
compute_k_min = @(H, A) max(0, -min(eig(A, H))) + 1e-6;
H = [1, 0.5; 0.5, 1/3];
Hinv = inv(H);

% Sweep mass values
m_vals_new = linspace(1, 9, 1000);
% m_vals_new = m_vals;

k_min_vals = zeros(size(m_vals_new));      % For open-loop instability
k22_min_vals = zeros(size(m_vals_new));    % For zero dynamics stability

for i = 1:length(m_vals_new)
    m = m_vals_new(i);
    prop.mass_density = m / (pi * prop.r^2 * prop.L);
    prop.M_bar = prop.mass_density * diag([Jx, Jy, Jz, A, A, A]);
    dGdq = dG_dq(zeros(2,1), prop);
    dGdz = Hinv * dGdq * Hinv;

    % Max stiffness such that zero dynamics remain stable
    k22_min_vals(i) = -dGdz(2,2) / 12;

    % Min stiffness to ensure open-loop is unstable
    k_min_vals(i) = compute_k_min(H, dGdq);
end

% Convert to inverse and log-scale
inv_k_min_vals = 1 ./ k_min_vals;
inv_k22_min_vals = 1 ./ k22_min_vals;

% Plot
p1 = plot(m_vals_new, log10(inv_k_min_vals), 'b-', 'LineWidth', 2);
hold on;
p2 = plot(m_vals_new, log10(inv_k22_min_vals), 'r', 'LineWidth', 2);
hold on;
% Overlay LaTeX-style conditions near each curve
text(2.5, 0.01, '$$\tilde{K}_{22} + \frac{\partial \tilde{G}_2}{\partial z_2} > 0$$', ...
     'Interpreter', 'latex', 'Color', 'r', 'FontSize', 20)

text(2.5, -0.4, '$$k H + \frac{\partial G}{\partial q} \succ 0$$', ...
     'Interpreter', 'latex', 'Color', 'b', 'FontSize', 20)

xlabel('Mass (kg)')
ylabel('log_{10}(1/k)','Interpreter','tex')
set(gca,'FontSize',18);
title('Control Feasibility Regions for the SIP ')
legend([p1 p2], ...
    {'Minimum stiffness for open-loop instability', ...
    'Maximum stiffness for zero dynamics stability'}, ...
    'Location', 'SouthWest', 'FontSize',20 ...
)
grid on;


ylim([log10(0.1) log10(100)])
% Folders for each controller
controllers = {'DDP', 'PFL', 'NPFL'};
base_path = '';  % Adjust if needed

% Preallocate result table
results = [];

% Loop through all combinations
for c = 1:length(controllers)
    controller = controllers{c};
    for i = 1:m_step:length(m_vals)
        m = m_vals(i);
        for j = 1:n_step:length(k_vals)
            k = k_vals(j);

            % Construct filename
            if controller == "DDP"
                filename = fullfile('DDP', "sim_m_" + m + "_k_" + k + ".mat");
            elseif controller == "NPFL"
                filename = fullfile('NPFL', "sim_npfl_m_" + m + "_k_" + k + ".mat");
            elseif controller == "PFL"
                filename = fullfile('PFL', "sim_pfl_m_" + m + "_k_" + k + ".mat");
            end

            % Load file and compute metrics
            data_file = data_path(fullfile('comparison_data', filename));
            if isfile(data_file)
                data = load(data_file);
                X_sim = data.X_sim;
                U_sim = data.U_sim;

                if all(X_sim(end,:) == 0) && all(U_sim(end,:) == 0)
                    success = false;
                    settling_time = NaN;
                    steady_state_error = NaN;
                    control_effort = NaN;
                else
                    err = vecnorm(X_sim(:,1:2), 2, 2);
                    threshold = 1e-2;
                    below_thresh = find(err < threshold, 1);

                    if isempty(below_thresh)
                        success = false;
                        settling_time = NaN;
                    else
                        success = true;
                        settling_time = below_thresh;
                        prop.title = "(m,k):"+"("+m+","+k+")";
                        prop.dt = 0.01;
                        % prop.video_filename = "iLQR_" + prop.E + "Pa";

                        timestamps = round(linspace(1,settling_time,5));
                        % if controller=="DDP"
                        %     plot_robot(X_sim, prop, timestamps);
                        % end
                    end

                    steady_state_error = norm(X_sim(end, :));
                    control_effort = sum(sum(U_sim.^2));  % L2 control effort

                end

                % Store results
                results(end+1).controller = controller;
                results(end).m = m;
                results(end).k = k;
                results(end).success = success;
                results(end).settling_time = settling_time;
                results(end).steady_state_error = steady_state_error;
                results(end).control_effort = control_effort;
            end
        end
    end
end

% Convert to table
results_table = struct2table(results);
% 
% % Filter only successful runs for plotting
valid = results_table.success;
% === DDP vs NPFL Boxplots ===
% Filter matched successful results
ddp_tbl  = results_table(strcmp(results_table.controller, 'DDP')  & results_table.success, :);
npfl_tbl = results_table(strcmp(results_table.controller, 'NPFL') & results_table.success, :);
[~, ia, ib] = intersect([ddp_tbl.m, ddp_tbl.k], [npfl_tbl.m, npfl_tbl.k], 'rows');
ddp_common  = ddp_tbl(ia, :); ddp_common.controller = repmat("DDP", height(ddp_common), 1);
npfl_common = npfl_tbl(ib, :); npfl_common.controller = repmat("NPFL", height(npfl_common), 1);
combined_tbl = [ddp_common; npfl_common];

figure('Color','w'); tiledlayout(1,3, 'Padding', 'compact', 'TileSpacing', 'compact');

nexttile;
boxplot(combined_tbl.settling_time, combined_tbl.controller, 'Symbol', '');
ylabel('Settling Time (steps)', 'Interpreter', 'latex', 'FontSize', 13);
title('Settling Time', 'Interpreter', 'latex');
% ylim([0 300]);
grid on; set(gca, 'FontSize', 13); box on;

nexttile;
boxplot(combined_tbl.steady_state_error, combined_tbl.controller, 'Symbol', '');
ylabel('Steady-State Error $\|x_N\|$', 'Interpreter', 'latex', 'FontSize', 13);
title('Steady-State Error', 'Interpreter', 'latex');
ylim([0 8e-5]);
grid on; set(gca, 'FontSize', 13); box on;

nexttile;
boxplot(combined_tbl.control_effort, combined_tbl.controller, 'Symbol', '');
ylabel('Control Effort $\sum u^2$', 'Interpreter', 'latex', 'FontSize', 13);
title('Control Effort', 'Interpreter', 'latex');
ylim([0 0.55e5]);
grid on; set(gca, 'FontSize', 13); box on;

sgtitle('DDP vs NPFL --- Matched Success Cases', 'Interpreter', 'latex', 'FontSize', 15, 'FontWeight', 'bold');



% === DDP vs PFL Boxplots ===
ddp_tbl  = results_table(strcmp(results_table.controller, 'DDP')  & results_table.success, :);
pfl_tbl  = results_table(strcmp(results_table.controller, 'PFL')  & results_table.success, :);
[~, ia, ib] = intersect([ddp_tbl.m, ddp_tbl.k], [pfl_tbl.m, pfl_tbl.k], 'rows');
ddp_common  = ddp_tbl(ia, :); ddp_common.controller = repmat("DDP", height(ddp_common), 1);
pfl_common  = pfl_tbl(ib, :); pfl_common.controller = repmat("PFL", height(pfl_common), 1);
combined_tbl = [ddp_common; pfl_common];

figure('Color','w'); tiledlayout(1,3, 'Padding', 'compact', 'TileSpacing', 'compact');

nexttile;
boxplot(combined_tbl.settling_time, combined_tbl.controller, 'Symbol', '');
ylabel('Settling Time (steps)', 'Interpreter', 'latex', 'FontSize', 13);
title('Settling Time', 'Interpreter', 'latex');
% ylim([0 300]);
grid on; set(gca, 'FontSize', 13); box on;

nexttile;
boxplot(combined_tbl.steady_state_error, combined_tbl.controller, 'Symbol', '');
ylabel('Steady-State Error $\|x_N\|$', 'Interpreter', 'latex', 'FontSize', 13);
title('Steady-State Error', 'Interpreter', 'latex');
% ylim([0 8e-5]);
grid on; set(gca, 'FontSize', 13); box on;

nexttile;
boxplot(combined_tbl.control_effort, combined_tbl.controller, 'Symbol', '');
ylabel('Control Effort $\sum u^2$', 'Interpreter', 'latex', 'FontSize', 13);
title('Control Effort', 'Interpreter', 'latex');
% ylim([0 0.55e5]);
grid on; set(gca, 'FontSize', 13); box on;

sgtitle('DDP vs PFL --- Matched Success Cases', 'Interpreter', 'latex', 'FontSize', 15, 'FontWeight', 'bold');

