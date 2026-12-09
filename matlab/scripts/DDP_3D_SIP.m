%% Clean Start
clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('SIP');



%% === SIP Model Setup ===

% Model configuration
prop.analytical = 1;           % Use analytical derivatives

% Model properties
prop.L = 1;                    % Length
P1 = @(X) 1;                % L₀ = 1
P2 = @(X) 2*X - 1;          % L₁
P3 = @(X) 6*X.^2 - 6*X + 1; % L₂

prop.B = @(X) [ ...
    0,         0,         0;          % twist (x)
    P1(X),     P2(X),     P3(X);      % bend (y)
    0,         0,         0;          % bend (z)
    0,         0,         0;          % shear (x)
    0,         0,         0;          % shear (y)
    0,         0,         0];         % extension
% 
% prop.B = @(X) [ ...
%     0,         0,         0;          % twist (x)
%     1,     X,     X^2;      % bend (y)
%     0,         0,         0;          % bend (z)
%     0,         0,         0;          % shear (x)
%     0,         0,         0;          % shear (y)
%     0,         0,         0];         % extension
prop.ndof = 3;                 % Degrees of freedom
prop.np = 10;                  % Number of discretization points
prop.h = 0.5;                 % Spatial step
prop.xi_star = [0;0;0;1;0;0];  % Desired strain

% Initial transformation matrix
prop.g_X_init = eye(4);
prop.g_X_init(:,1) = [0; 0; 1; 0];
prop.g_X_init(:,3) = [-1; 0; 0; 0];

% Material properties
prop.E = 4e6;                  % Young's modulus
prop.v = 0.5;                  % Poisson’s ratio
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

%%

%% === SIP Model Setup ===

% Model configuration
propDDP.analytical = 1;           % Use analytical derivatives

% Model propDDPerties
propDDP.L = 1;                    % Length
propDDP.B = @(X) [0 0 ; 1 X  ; zeros(4, 2)]; % Curvature basis function
propDDP.ndof = 2;                 % Degrees of freedom
propDDP.np = 10;                  % Number of discretization points
propDDP.h = 0.5;                 % Spatial step
propDDP.xi_star = [0;0;0;1;0;0];  % Desired strain

% Initial transformation matrix
propDDP.g_X_init = eye(4);
propDDP.g_X_init(:,1) = [0; 0; 1; 0];
propDDP.g_X_init(:,3) = [-1; 0; 0; 0];

% Material propDDPerties
propDDP.E = 4e6;                  % Young's modulus
propDDP.v = 0.5;                  % Poisson’s ratio
propDDP.G = propDDP.E / (2*(1 + propDDP.v));  % Shear modulus

% Geometry and mass/inertia
propDDP.r = 0.03;
Jy = (pi/4)*propDDP.r^4;
Jz = Jy; Jx = Jy + Jz;
A = pi*propDDP.r^2;
propDDP.M_bar = 1e3 * diag([Jx, Jy, Jz, A, A, A]);
propDDP.Sigma = diag([propDDP.G*Jx, propDDP.E*Jy, propDDP.E*Jz, A*propDDP.E, A*propDDP.G, A*propDDP.G]);
propDDP.Upsilon = 1e4 * diag([Jx, 3*Jy, 3*Jz, 3*A, A, A]);

% System matrices
propDDP.K = computeK(propDDP);
propDDP.D = computeD(propDDP);
propDDP.G_bar = [0; 0; 0; 0; 0; -9.81];  % Gravity vector


%% === Equilibrium Calculation & Visualization ===

q_eq_0 = [8; -6; 0 ];  % Initial guess
q_eq = fsolve(@(q) equilibrium_nonzero_tau(q, 0, prop), q_eq_0);  % Solve equilibrium


H    = [1 1/2 ; 1/2 1/3];
Hinv  = [4 -6; -6 12];
Hx = [ H zeros(2,2); zeros(2,2) H ] ;

z_best = fit_affine_from_points(q_eq, prop, propDDP);

[points,~,~,~,~] = FK(z_best, propDDP);  % Forward kinematics
[points2,~,~,~,~] = FK(q_eq, prop);  % Forward kinematics

% Plot configuration
plot(points(1, :), points(3, :), 'LineWidth', 4);
hold on;
plot(points2(1, :), points2(3, :), 'LineWidth', 4);

axis equal; grid on;
xlim([-1 1]); ylim([-1 1]);
prop.qeq = q_eq;



%% === DDP Setup ===

t_sim = 3;

propDDP.dt = 0.001;
ddp.dt = propDDP.dt;
ddp.Nx = propDDP.ndof * 2;
ddp.Nu = 1;
ddp.N = round((t_sim-1) / propDDP.dt);
Nx = ddp.Nx; Nu = ddp.Nu; N = ddp.N;

% Initial states
ddp.xinit = [z_best; zeros(propDDP.ndof,1)];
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


fd = @(x, u) x + propDDP.dt * dynamicsSIP(x, u, propDDP);
fd2 = @(x, u) x + propDDP.dt * dynamicsSIP(x, u, prop);

derivatives = @(x, u) compute_derivatives(x, u, propDDP);


ddp.use_ddp=0;

%% === Closed-Loop Simulation ===
tic
Nddp = 1/ propDDP.dt;
cost_mpc = QuadraticCost( ...
    0.1 * blkdiag(1, 1, 1, 1), ...
    1, ...
    1e5 * blkdiag(1, 1, 1, 1), ...
    zeros(Nddp+1, Nx), ...
    zeros(Nddp, Nu), ...
    0);

ddp.x_goal = zeros(Nddp+1, Nx);ddp.N = Nddp;

ddp.U0 = zeros(Nddp,1);
ddp.max_iters = 1;
clc; close all;
X_sim = zeros(N+1, 6);
U_sim = zeros(N, 1);
X_sim(1,:) = [prop.qeq; zeros(prop.ndof,1)];

for i = 1:N
    % err = X_sim(i,:)' - X(i,:)';
    % U_sim(i) = U(i)  - ddp.K{i} * err - ddp.l{i};

    [X, U, ddp] = DDPsolver(fd, derivatives, cost_mpc, ddp);
    % U(1) = max( -0.15, min(U(1), 0.15 ) );
    X_sim(i+1,:) = (fd2(X_sim(i,:)', U(1)))';
    X_sim(i+1,:) 
    U_sim(i) = U(1);
    U(1)

    z_t    = fit_affine_from_points(X_sim(i,1:3)',   prop, propDDP);
    

    z_tp1  = fit_affine_from_points(X_sim(i+1,1:3)', prop, propDDP);
    
    % Step 2: Compute finite-difference velocity
    if i==1
        z_dot = (z_tp1 - z_t) / (propDDP.dt);
    else
        z_prev = fit_affine_from_points(X_sim(i-1,1:3)', prop, propDDP);
         z_dot = (z_tp1 - z_t) / (propDDP.dt);
    end

    if norm(z_tp1 - z_t)< 1e-3
        z_dot = [0;0];
    end
    
    
    z_dot
    % project_strain_to_affine(X_sim(i+1,4:6),prop.L)
    % X_sim(i+1,4:6)
    ddp.x0 = [z_tp1' z_dot'];
    ddp.U0 = [U(2:end);0];
    % if norm(z_tp1) < 1e-2
    %       % break
    %       disp("whaa")
    % end
end
toc
%%
% Plot Control & States
k = propDDP.dt*(1:N);

figure;
subplot(1,2,2);
stairs(k, U_sim(1:N), 'LineWidth', 4); hold on;
% stairs(k, U, 'k--', 'LineWidth', 2);
xlabel('$t \ (s)$','Interpreter','latex');
ylabel('$u(t)$','Interpreter','latex');
title('Control Input Over Time');
legend({'$u$', '$u_{ref}$'}, 'Interpreter','latex');
grid on; set(gca,'FontSize',25);

subplot(1,2,1);
stairs(k, X_sim(1:N,1), 'b', 'LineWidth', 4); hold on;
% stairs(k, X(1:end-1,1), 'k--', 'LineWidth', 2);
stairs(k, X_sim(1:N,2), 'g', 'LineWidth', 4);hold on;
stairs(k, X_sim(1:N,3), 'r', 'LineWidth', 4);

% stairs(k, X(1:end-1,2), 'k--', 'LineWidth', 2);
xlabel('$t \ (s)$','Interpreter','latex');
ylabel('$q_0(t),q_1(t)$','Interpreter','latex');
title('State Evolution');
legend({'$q_1$', '$q_{ref,1}$', '$q_2$', '$q_{ref,2}$'}, 'Interpreter','latex');
grid on; set(gca,'FontSize',25);

figure;

stairs(k, X_sim(1:N,4), 'b', 'LineWidth', 4); hold on;
% stairs(k, X(1:end-1,1), 'k--', 'LineWidth', 2);
stairs(k, X_sim(1:N,5), 'g', 'LineWidth', 4);hold on;
stairs(k, X_sim(1:N,6), 'r', 'LineWidth', 4);

% stairs(k, X(1:end-1,2), 'k--', 'LineWidth', 2);
xlabel('$t \ (s)$','Interpreter','latex');
ylabel('$q_0(t),q_1(t)$','Interpreter','latex');
title('State Evolution');
legend({'$\dot{q}_1$', '$\dot{q}_{2}$', '$\dot{q}_3$'}, 'Interpreter','latex');
grid on; set(gca,'FontSize',25);

% Cost plot
figure;
plot(ddp.total_costs, 'b', 'LineWidth', 2);
xlabel('Iteration (k)');
ylabel('Total Cost');
grid on;

%% 
% Robot visualization
prop.dt = propDDP.dt;
prop.title = "SIP iLQR E=" + prop.E + "Pa";
prop.video_filename = "iLQR_higher_order_" + prop.E + "Pa";
timestamps = 1:1:300;
plot_robot(X_sim, prop, timestamps);

%% === Helper Function: Derivatives ===

function [fx, fu] = compute_derivatives(x, u, prop)
    dt = prop.dt; ndof = prop.ndof;
    q = x(1:ndof); qd = x(ndof+1:end);

    if prop.analytical == 0
        [dFD_dq, dFD_dqd] = dynamicsGradientSIPNum(x, u, prop);
        dFD_du = dFD_du_SIP(x, u, prop);
    else
        prop.np = 10;
        xd = dynamicsSIP(x, u, prop);
        qdd = xd(ndof+1:end);
        [dFD_dq, dFD_dqd, dFD_du] = dynamicsGradientSIP(q, qd, qdd, u, prop);
    end

    fx = eye(ndof*2) + dt * [zeros(ndof), eye(ndof); dFD_dq, dFD_dqd];
    fu = [zeros(ndof,1); dt * dFD_du];
end

function z_opt = fit_affine_from_points(q, prop, propDDP)
% Fits affine strain z to match FK positions of full strain q
% at midpoint and tip using squared error

    % Get FK points from full model
    r_full = FK_points(q, prop);     % Output is [N x 3]
    p_mid_full = r_full(:, 2);       % Midpoint
    p_tip_full = r_full(:, end);       % Tip

    % Cost function with correct FK call
    cost_fn = @(z) cost_from_fk(z, p_mid_full, p_tip_full, propDDP);

    % Initial guess
    z0 = q(1:2);

    % Optimization
    opts = optimset('Display', 'off');
    z_opt = fminsearch(cost_fn, z0, opts);
end

function cost = cost_from_fk(z, p_mid_target, p_tip_target, propDDP)
    z = z(:);  % Ensure column vector
    r_affine = FK_points(z, propDDP);  % Compute FK for affine strain
    p_mid = r_affine(:, 2);
    p_tip = r_affine(:, end);

    % Squared error at midpoint and tip
    cost = norm(p_mid - p_mid_target)^2 + norm(p_tip - p_tip_target)^2;
end
function z = project_strain_to_affine(q, L)
% Projects a higher-order polynomial strain field to an affine approximation.
% INPUT:
%   q - [n x 1] vector of coefficients for q0 + q1*X + q2*X^2 + ...
%   L - length of domain
% OUTPUT:
%   z - [2 x 1] vector [z0; z1] such that xi_affine(X) = z0 + z1*X best fits xi(X)

    if isrow(q)
        q = q'; % Ensure it's a column vector
    end

    n = length(q);

    % Compute integrals of q_i * X^i and q_i * X^(i+1)
    I0 = 0;
    I1 = 0;
    for i = 0:n-1
        I0 = I0 + q(i+1) * L^(i+1) / (i+1);
        I1 = I1 + q(i+1) * L^(i+2) / (i+2);
    end

    % Inner products of basis functions over [0, L]
    A = [L,         0.5*L^2;
         0.5*L^2,   (1/3)*L^3];

    b = [I0; I1];

    % Solve least squares projection
    z = A \ b;
end


