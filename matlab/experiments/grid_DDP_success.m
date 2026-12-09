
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

success_DDP = zeros(length(m_vals), length(k_vals));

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
             success_DDP(i,j) = -1;
             fprintf('m=%.2f, k=%.2f | DDP=%d \n', ...
               m, k, success_DDP(i,j));
            continue;
        end

        %% Equilibrium
        q_eq_0 = [8; -6];
        q_eq = fsolve(@(q) equilibrium_nonzero_tau(q, 0, prop), q_eq_0);
        prop.qeq = q_eq;
        prop.xinit = [prop.qeq; zeros(2,1)];
        prop.dt = 0.01;
        fd = @(x, u) x + prop.dt * dynamicsSIP(x, u, prop);

        %% DDP


        t_sim = 20;
        
        prop.dt = 0.01;
        ddp.dt = prop.dt;
        ddp.Nx = prop.ndof * 2;
        ddp.Nu = 1;
        ddp.N = round((t_sim-1) / prop.dt);
        Nx = ddp.Nx; Nu = ddp.Nu; N = ddp.N;
        
        % Initial states
        ddp.xinit = [prop.qeq; zeros(prop.ndof,1)];
        ddp.x0 = ddp.xinit;
        ddp.x_goal = zeros(N+1, Nx);
        
        
        
        
        cost = QuadraticCost( ...
            0.1 * blkdiag(1, 1, 1, 1), ...
            1e3, ...
            1e5 * blkdiag(20, 10, 1, 1), ...
            ddp.x_goal, ...
            zeros(N, Nu), ...
            0);
        
        
        % DDP options
        ddp.tolerence = 1e-8;
        ddp.max_iters = 1000;
        ddp.alpha = 0.5;
        ddp.mu = 1e-6;
        ddp.alphas = 10.^linspace(0, -3, 11);
        ddp.zMin = 0;
        ddp.U0 = zeros(N, Nu);
        ddp.umax = 5;
        ddp.umin = -5;
        ddp.mu_merit = 10;       % initial merit weight
        ddp.mu0 = 10;            % merit base increment
        ddp.kappa_d = 1e-3;
        
        
        fd = @(x, u) x + prop.dt * dynamicsSIP(x, u, prop);
        derivatives = @(x, u) compute_derivatives(x, u, prop);
        
        
        %% === Closed-Loop Simulation ===
        % cost_mpc = QuadraticCost( ...
        %     0.1 * blkdiag(1, 1, 1, 1), ...
        %     1, ...
        %     1e5 * blkdiag(20, 10, 1, 1), ...
        %     zeros(101, Nx), ...
        %     zeros(100, Nu), ...
        %     0);
        % ddp.x_goal = zeros(101, Nx);ddp.N = 100;
        % 
        % ddp.U0 = zeros(100,1);
        % ddp.max_iters = 1;
        % 
        % X_sim = zeros(N+1, Nx);
        % U_sim = zeros(N, Nu);
        % X_sim(1,:) = [prop.qeq; zeros(prop.ndof,1)];
        % 
        % for t = 1:N
        %     % err = X_sim(i,:)' - X(i,:)';
        %     % U_sim(i) = U(i)  - ddp.K{i} * err - ddp.l{i};
        % 
        %     [X, U, ddp] = DDPsolver(fd, derivatives, cost_mpc, ddp);
        % 
        %     X_sim(t+1,:) = (fd(X_sim(t,:)', U(1)))';
        %     X_sim(t+1,:)
        %     U_sim(t) = U(1);
        %     U(1)
        %     ddp.x0 = X_sim(t+1,:);
        %     ddp.U0 = [U(2:end);0];
        %     if ddp.success ==0
        %         break
        %     end
        % end
        file = data_path(fullfile('comparison_data', 'DDP', "sim_m_"+m+"_k_"+k+".mat"));
        load(file);


        if norm(X_sim(end,1:2)') < 1e-3
            success_DDP(i,j) = 1;
        end
         if norm(X_sim(end,1:4)') ==0
            success_DDP(i,j) = 0;
        end

        
        fprintf('m=%.2f, k=%.2f | col=%d\n', ...
            m, k, success_DDP(i,j));
    end
end

%% Define custom colormap: [-1 = yellow, 0 = light red, 1 = light green]
% Convert to color map indices: -1 → 1, 0 → 2, 1 → 3
to_idx = @(x) x + 2;
Z1 = to_idx(success_DDP)';

% Define colormap: [yellow, light red, light green]
cmap = [
    1.0, 1.0, 0.6;  % open-loop stable
    1.0, 0.6, 0.6;  % fail
    0.6, 1.0, 0.6   % success
];

% Plot with log-scaled y-axis
figure;

imagesc(m_vals, log10(inv_k_vals), Z1);
set(gca, 'YDir', 'normal');
colormap(gca, cmap);
caxis([1 3]);
yticks(log10(inv_k_vals));
yticklabels(arrayfun(@(x) sprintf('%.2f', x), inv_k_vals, 'UniformOutput', false));
xlabel('Mass (m)');
ylabel('(1 / Stiffness)');
title('Collocated PFL Success');
colorbar('Ticks', [1 2 3], 'TickLabels', {'Open-Loop Stable', 'Fail', 'Success'});
axis tight;

% subplot(1,2,2);
% imagesc(m_vals, log10(inv_k_vals), Z2);
% set(gca, 'YDir', 'normal');
% colormap(gca, cmap);
% caxis([1 3]);
% yticks(log10(inv_k_vals));
% yticklabels(arrayfun(@(x) sprintf('%.2f', x), inv_k_vals, 'UniformOutput', false));
% xlabel('Mass (m)');
% ylabel('(1 / Stiffness)');
% title('Non-Collocated PFL Success');
% colorbar('Ticks', [1 2 3], 'TickLabels', {'Open-Loop Stable', 'Fail', 'Success'});
% axis tight;

sgtitle('DDP controller Success Heatmaps (log-scale 1/k)');



%% === Helper Function: Derivatives ===

function [fx, fu] = compute_derivatives(x, u, prop)
    dt = prop.dt; ndof = prop.ndof;
    q = x(1:ndof); qd = x(ndof+1:end);

    if prop.analytical == 0
        [dFD_dq, dFD_dqd] = dynamicsGradientSIPNum(x, u, prop);
        dFD_du = dFD_du_SIP(x, u, prop);
    else
        xd = dynamicsSIP(x, u, prop);
        qdd = xd(ndof+1:end);
        [dFD_dq, dFD_dqd, dFD_du] = dynamicsGradientSIP(q, qd, qdd, u, prop);
    end

    fx = eye(ndof*2) + dt * [zeros(ndof), eye(ndof); dFD_dq, dFD_dqd];
    fu = [zeros(ndof,1); dt * dFD_du];
end
