
%% Grid Evaluation of PFL Controllers (Collocated & Non-Collocated)
clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('SIP');


% Parameters
m_vals = linspace(1, 9, 9);
inv_k_vals = logspace(log10(0.1), log10(100), 20);  % 1/k from 0.1 to 100
k_vals = 1 ./ inv_k_vals;
threshold = 1e-2;

H = [1 0.5; 0.5 1/3];
compute_k_min = @(H, A) max(0, -min(eig(A, H))) + 1e-6;

success_collocated = zeros(length(m_vals), length(k_vals));
success_noncollocated = zeros(length(m_vals), length(k_vals));

for i = 1:length(m_vals)
    for j = 1:length(k_vals)
        m = m_vals(i);
        k = k_vals(j);
        % k = 1 / inv_k;

        %% === SIP Model Setup ===
        prop.analytical = 1;
        prop.L = 1;
        prop.k = k;
        prop.m = m;
        prop.B = @(X) [0 0; 1 X; zeros(4, 2)];
        prop.ndof = 2;
        prop.np = 10;
        prop.h = 0.01;
        prop.xi_star = [0;0;0;1;0;0];
        prop.g_X_init = eye(4);
        prop.g_X_init(:,1) = [0; 0; 1; 0];
        prop.g_X_init(:,3) = [-1; 0; 0; 0];
        prop.E = 1e6;
        prop.damping_coef = 1e4;
        prop.r = 0.05;
        Jy = (pi/4)*prop.r^4;
        Jz = Jy; Jx = Jy + Jz;
        A = pi*prop.r^2;
        prop.mass_density = prop.m / (pi * prop.r^2 * prop.L);
        prop.M_bar = prop.mass_density * diag([Jx, Jy, Jz, A, A, A]);
        prop.K = prop.k * [prop.L prop.L^2/2; prop.L^2/2 prop.L^3/3];
        prop.D = 3 * prop.damping_coef * Jy * [prop.L prop.L^2/2; prop.L^2/2 prop.L^3/3];
        prop.G_bar = [0; 0; 0; 0; 0; -9.81];

        dGdq = dG_dq(zeros(2,1), prop);
        k_min = compute_k_min(H, dGdq);
        if k > k_min
             success_collocated(i,j) = -1;
             success_noncollocated(i,j) = -1;
             fprintf('m=%.2f, k=%.2f | col=%d, noncol=%d\n', ...
               m, k, success_collocated(i,j), success_noncollocated(i,j));
            continue;
        end

        %% Equilibrium
        q_eq_0 = [8; -6];
        q_eq = fsolve(@(q) equilibrium_nonzero_tau(q, 0, prop), q_eq_0);
        prop.qeq = q_eq;
        prop.xinit = [prop.qeq; zeros(2,1)];
        prop.dt = 0.01;
        fd = @(x, u) x + prop.dt * dynamicsSIP(x, u, prop);

        %% Gain for Non-Collocated
        ndof = prop.ndof;
        f   = nonCollocatedClosedLoop([0;0;0;0], 0, prop);
        FD  = f(ndof+1:end);
        eps = 1e-4;
        dFD_dq  = zeros(ndof); dFD_dqd = zeros(ndof); dFD_du = 0;
        for d = 1:ndof
            dir = zeros(2*ndof,1); dir(d) = eps;
            f_eps = nonCollocatedClosedLoop([0;0;0;0] + dir, 0, prop);
            dFD_dq(:,d) = (f_eps(ndof+1:end) - FD) / eps;

            dir = zeros(2*ndof,1); dir(ndof+d) = eps;
            f_eps = nonCollocatedClosedLoop([0;0;0;0] + dir, 0, prop);
            dFD_dqd(:,d) = (f_eps(ndof+1:end) - FD) / eps;
        end
        f_eps = nonCollocatedClosedLoop([0;0;0;0], eps, prop);
        dFD_du = (f_eps(ndof+1:end) - FD) / eps;

        A_lin = [zeros(ndof), eye(ndof); dFD_dq, dFD_dqd];
        B_lin = [zeros(ndof,1); dFD_du];
        [prop.K_gain,~,~] = lqr(A_lin, B_lin, 1*eye(4), 1);

        %% Sim Collocated
        N = 2000; Nx = 4;
        X_sim = zeros(N+1, Nx); X_sim(1,:) = prop.xinit;
        U_sim = zeros(N, 1);
        for t = 1:N
            u = collocatedPFLController(X_sim(t,:)', prop);
            X_sim(t+1,:) = fd(X_sim(t,:)', u)';
            U_sim(t) = u;
        end

        err = vecnorm(X_sim(:,1:2), 2, 2);
        threshold = 1e-2;
        below_thresh = find(err < threshold, 1);

        if isempty(below_thresh)
            ssuccess_collocated(i,j) = 0;
        else
            success_collocated(i,j) = 1;
        end
        % if norm(X_sim(end,1:2)') < threshold
        %     success_collocated(i,j) = 1;
        % end
        file = data_path(fullfile('comparison_data', 'PFL', "sim_pfl_m_"+m+"_k_"+k+".mat"));
        save(file,"X_sim","U_sim")

        %% Sim Non-Collocated
        X_sim = zeros(N+1, Nx); X_sim(1,:) = prop.xinit;
                U_sim = zeros(N, 1);

        for t = 1:N
            u = noncollocatedPFLController(X_sim(t,:)', prop);
            X_sim(t+1,:) = fd(X_sim(t,:)', u)';
            U_sim(t) = u;
        end
        X_sim(end,1:2)

        err = vecnorm(X_sim(:,1:2), 2, 2);
        threshold = 1e-2;
        below_thresh = find(err < threshold, 1);

        if isempty(below_thresh)
            success_noncollocated(i,j) = 0;
        else
            success_noncollocated(i,j) = 1;
        end

        % if norm(X_sim(end,1:2)') < threshold
        %     success_noncollocated(i,j) = 1;
        % end
        file = data_path(fullfile('comparison_data', 'NPFL', "sim_npfl_m_"+m+"_k_"+k+".mat"));
        save(file,"X_sim","U_sim")


        fprintf('m=%.2f, k=%.2f | col=%d, noncol=%d\n', ...
            m, k, success_collocated(i,j), success_noncollocated(i,j));
    end
end

%% Define custom colormap: [-1 = yellow, 0 = light red, 1 = light green]
% Convert to color map indices: -1 → 1, 0 → 2, 1 → 3
% to_idx = @(x) x + 2;
% Z1 = to_idx(success_collocated)';
% Z2 = to_idx(success_noncollocated)';
% Z3 = to_idx(success_DDP)';
% 
% % Define colormap: [yellow, light red, light green]
% cmap = [
%     1.0, 1.0, 0.6;  % open-loop stable
%     1.0, 0.6, 0.6;  % fail
%     0.6, 1.0, 0.6   % success
% ];
% 
% % Plot with log-scaled y-axis
% figure;
% 
% imagesc(m_vals, log10(inv_k_vals), Z3);
% set(gca, 'YDir', 'normal');
% colormap(gca, cmap);
% caxis([1 3]);
% yticks(log10(inv_k_vals));
% yticklabels(arrayfun(@(x) sprintf('%.2f', x), inv_k_vals, 'UniformOutput', false));
% xlabel('Mass (m)');
% ylabel('(1 / Stiffness)');
% colorbar('Ticks', [1 2 3], 'TickLabels', {'Open-Loop Stable', 'Fail', 'DDP'});
% axis tight;

% Assuming you have these:
% success_collocated (logical matrix)
% success_noncollocated (logical matrix)
% success_DDP (logical matrix)
% m_vals and inv_k_vals already defined

% === Create combined success map ===
% 3-bit encoding: 
%   1 = collocated PFL success
%   2 = non-collocated PFL success
%   4 = DDP success
% m_vals = linspace(1, 9, 9);
% inv_k_vals = logspace(log10(0.1), log10(100), 20);  % 1/k from 0.1 to 100
% k_vals = 1 ./ inv_k_vals;
% load("success_PFL.mat");
% load("success_DDP.mat");
% success_combined = ...
%     (success_collocated) + ...
%     (success_noncollocated) + ...
%     (success_DDP);
% [M, N] = size(success_combined);
% Z_combined = zeros(M,N);
% for i = 1:M
%     for j = 1:N
%         if success_combined(i,j) <0
%             val = 1;
%         elseif success_combined(i,j) ==3
%             val = 2;
%         elseif success_combined(i,j) ==2
%             val = 3;
%         elseif success_combined(i,j) ==1
%             val = 4;
%         elseif success_combined(i,j) == 0
%             val = 5;
%         end
%         % Do something with val
%         Z_combined(i,j) = val;
%     end
% end
% 
% Z_combined= Z_combined';
% % === Plot ===
% figure;
% imagesc(m_vals, log10(inv_k_vals), Z_combined);
% set(gca, 'YDir', 'normal');
% yticks(log10(inv_k_vals));
% yticklabels(arrayfun(@(x) sprintf('%.2f', x), inv_k_vals, 'UniformOutput', false));
% xlabel('Mass (m)');
% ylabel('(1 / Stiffness)');
% axis tight;
% 
% 
% % === Define color map (8 unique combinations) ===
% map = [
%     1   1   0.4;   % 1: Open-loop stable (Yellow)
%     0.7 1   0.7;   % 2: Collocated PFL (Light green)
%     0.4 0.9 0.4;   % 3: Non-Collocated PFL (Medium green)
%     0.1 0.7 0.1    % 4: DDP only (Dark green)
%     1   0.3 0.3;   % 0: Fail (Red)
% 
% ];
% 
% colormap(map);
% colorbar('Ticks', 1:5, 'TickLabels', {
%     'Open-Loop Stable', ...
%     'PFL Collocated', ...
%     'PFL Non-Collocated', ...
%     'DDP',...
%     'Fail'
% 
% });
% 
% hold on;
% 
% compute_k_min = @(H, A) max(0, -min(eig(A, H))) + 1e-6;
% H = [1, 0.5; 0.5, 1/3];
% 
% 
% % Sweep mass values
% m_vals_new = linspace(1, 9, 100);
% k_min_vals = zeros(size(m_vals_new));
% k22_min_vals = zeros(size(m_vals_new));
% 
% 
% for i = 1:length(m_vals_new)
%     m = m_vals_new(i);
%     prop.mass_density = m / (pi * prop.r^2 * prop.L) ;
%     prop.M_bar = prop.mass_density * diag([Jx, Jy, Jz, A, A, A]);
%     dGdq = dG_dq(zeros(2,1),prop);
%     k22_min_vals(i)= -3*dGdq(2,2);
%     k_min_vals(i) = compute_k_min(H, dGdq);
% end
% 
% inv_k_min_vals = 1 ./ k_min_vals;
% inv_k22_min_vals = 1 ./ k22_min_vals;


% Plot
% plot(m_vals_new, log10(inv_k_min_vals), 'LineWidth', 2);
% hold on;
% plot(m_vals_new, log10(inv_k22_min_vals), 'LineWidth', 2);
% 
% xlabel('Mass (m)');
% ylabel('1 / k');
% grid on;
