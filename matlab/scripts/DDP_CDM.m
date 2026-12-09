%% Clean Start
clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('CDM');


%% === SIP Model Setup ===

% Model configuration
prop.analytical = 1;           % Use analytical derivatives

% Model properties
prop.L = 1;                    % Length
prop.B = @(X) [0 0; 1 X ; zeros(4, 2)]; % Curvature basis function

% prop.B = @(X) [ 0 0 0 0 0;
% 1 (2*X - 1) (6*X.^2 - 6*X  + 1) (20*X.^3 - 30*X.^2 + 12*X - 1) (70*X.^4 -140*X.^3 + 90*X.^2 - 20*X + 1);          % p4(X) = 70X^4 – 140X^3 + 90X^2 – 20X + 1
% zeros(4, 5)];

% prop.B = @(X) [ zeros(1,12);
%                 1 (2*X - 1) (6*X.^2 - 6*X  + 1) (20*X.^3 - 30*X.^2 + 12*X - 1) (70*X.^4 -140*X.^3 + 90*X.^2 - 20*X + 1) zeros(1,7); 
%                 zeros(1,5) 1 (2*X - 1) (6*X.^2 - 6*X  + 1) (20*X.^3 - 30*X.^2 + 12*X - 1) (70*X.^4 -140*X.^3 + 90*X.^2 - 20*X + 1) 0 0; 
%                 zeros(1,10) 1 (2*X - 1) ;
%                 zeros(2, 12)];
% prop.B = @(X) [ zeros(1,4);
%                 1 (2*X - 1) zeros(1,2); 
%                 zeros(1,2) 1 (2*X - 1) ; 
%                 zeros(3, 4)];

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
prop.dist = 0;
%% === Equilibrium Calculation & Visualization ===

q_eq_0 = [8;-11];  % Initial guess
q_eq = fsolve(@(q) equilibrium_nonzero_tau(q, 0, prop), q_eq_0);  % Solve equilibrium

q_goal = fsolve(@(q) equilibrium_nonzero_tau(q, -6, prop), q_eq_0);  % Solve equilibrium

H    = [1 1/2 ; 1/2 1/3];
Hinv  = [4 -6; -6 12];

[points,~,~,~,~] = FK(q_eq , prop);  % Forward kinematics

% Plot configuration
plot(points(1, :), points(3, :), 'LineWidth', 4);
hold on;
axis equal; grid on;
xlim([-1 1]); ylim([-1 1]);
prop.qeq = q_eq;

%% === DDP Setup ===

prop.dt = 0.01;
ddp.Nx = prop.ndof * 2;
ddp.Nu = 1;
ddp.N = round(3 / prop.dt);
Nx = ddp.Nx; Nu = ddp.Nu; N = ddp.N;

% Initial states
ddp.xinit = [prop.qeq; zeros(prop.ndof,1)];
ddp.x0 = ddp.xinit;
ddp.x_goal = zeros(N+1, Nx);
% for i=1:N+1
%     ddp.x_goal(i,2)  = 8;
%     ddp.x_goal(i,3)  = -11;
% end
% cost = QuadraticCost( ...
%     0.1 * blkdiag(1, 1, 1, 1), ...
%     1, ...
%     1e5 * blkdiag(15, 5, 1, 1), ...
%     ddp.x_goal, ...
%     zeros(N, Nu), ...
%     0);

% Cost Function
% cost = QuadraticCost( ...
%     0.1 * blkdiag(0.01, 0.01, 1, 1), ...
%     1, ...
%     1e5 * blkdiag(15, 5, 1, 1), ...
%     ddp.x_goal, ...
%     zeros(N, Nu), ...
%     100);
% 
cost = QuadraticCost( ...
    0.1 * blkdiag(1,1,1,1), ...
    1, ...
    1e5 * blkdiag(20,10,1,1 ), ...
    ddp.x_goal, ...
    zeros(N, Nu), ...
    0);

Hx = [ H zeros(2,2); zeros(2,2) H ] ;

% cost = QuadraticCost( ...
%     1e-4 * Hx' * blkdiag(1, 1, 1, 1) * Hx, ...
%     1, ...
%     1e4 * Hx' * blkdiag(2,2, 1, 1) * Hx, ...
%     ddp.x_goal, ...
%     zeros(N, Nu), ...
%     10);

% 1e5 
% cost = QuadraticCost( ...
%     0.0001 * Hx' *  blkdiag(5, 5, 10000, 10000) * Hx, ...
%     1, ...
%     1e4 * Hx' *blkdiag(20, 10, 1, 1) * Hx, ...
%     ddp.x_goal, ...
%     zeros(N, Nu), ...
%     1);
% 
% 1e4
% cost = QuadraticCost( ...
%     0.0001 * Hx' *  blkdiag(5, 5, 10000, 10000) * Hx, ...
%     1e3, ...
%     1e6 * Hx' *blkdiag(20, 10, 1, 1) * Hx, ...
%     ddp.x_goal, ...
%     zeros(N, Nu), ...
%     1);

% cost = QuadraticCost( ...
%     0.1 * Hx' *  blkdiag(5, 5, 5, 5) * Hx, ...
%     1e3, ...
%     1e6 * Hx' *blkdiag(20, 10, 1, 1) * Hx, ...
%     ddp.x_goal, ...
%     zeros(N, Nu), ...
%     100);

% DDP options
ddp.tolerence = 1e-5;
ddp.max_iters = 1000;
ddp.alpha = 0.5;
ddp.mu = 1e-6;
ddp.alphas = 10.^linspace(0, -3, 11);
ddp.zMin = 0;
ddp.U0 = zeros(N, Nu);
% load("1e4_U_cost.mat");
% ddp.U0 = U;
% load("U_init.mat");
% ddp.U0 = U;
% ddp.U0(1:200,Nu) = U;

fd = @(x, u) x + prop.dt * dynamicsSIP(x, u, prop);
derivatives = @(x, u) compute_derivatives(x, u, prop);

% % Solve DDP
ddp.use_ddp = 0;
tic;
[X, U, ddp] = DDPsolver(fd, derivatives, cost, ddp);
toc;

%% === Closed-Loop Simulation ===
N=2000
clc; close all;
X_sim = zeros(N+1, Nx);
U_sim = zeros(N, Nu);
data = readmatrix(data_path('trajectory.csv'));

X = data(:, 2:5);  % q1, q2, q1d, q2d
U_sim = data(:, 5);    % control input
X_sim(1,:) = X(1,:);


% Extract state and control
% X_sim = data(:, 2:5);  % q1, q2, q1d, q2d
U_sim = data(:, 6);    % control input
for i = 1:N
    % err = X_sim(i,:)' - X(i,:)';
    % U_sim(i) = U(i)  - ddp.K{i} * err - ddp.l{i};
    X_sim(i+1,:) = (fd(X_sim(i,:)', U_sim(i)))';
end
%%
%% === Closed-Loop Simulation ===
tic
ddp.x_goal = zeros(100+1, Nx);
for i=1:100+1
    ddp.x_goal(i,:)  = [q_goal;0;0]';
end
cost = QuadraticCost( ...
    0.0001 * blkdiag(5, 5,  5, 5), ...
    1e3, ...
    1e6 * blkdiag(20, 20, 10, 10 ), ...
    ddp.x_goal, ...
    -6*ones(100, Nu), ...
    0);


ddp.N = 100;
ddp.U0 = zeros(100,1);
ddp.max_iters = 1;
clc; close all;
X_sim = zeros(N+1, Nx);
U_sim = zeros(N, Nu);
X_sim(1,:) = ddp.xinit';
for i = 1:N
    % err = X_sim(i,:)' - X(i,:)';
    % U_sim(i) = U(i)  - ddp.K{i} * err - ddp.l{i};

    [X, U, ddp] = DDPsolver(fd, derivatives, cost, ddp);
    % U(1) = max( -10, min(U(1), ) )
    X_sim(i+1,:) =  ( X_sim(i,:)' + prop.dt * dynamicsSIP(X_sim(i,:)', U(1), prop) )';
    if i>=300 && i<=330
        prop.dist = 1;
    else 
        prop.dist = 0;
    end 
    % X_sim(i+1,:) = (fd(X_sim(i,:)', U(1)))';
    X_sim(i+1,:) 
    U_sim(i) = U(1);
    U(1)
    ddp.x0 = X_sim(i+1,:);
    ddp.U0 = [U(2:end);0];
    % if norm(X_sim(i,1:2)') < 1e-2
    %       break
    %       disp("whaa")
    % end
end
toc
%%
% Plot Control & States
N=500
k = prop.dt*(1:N);

figure;
subplot(1,2,2);
stairs(k, U_sim, 'LineWidth', 4); hold on;
% stairs(k, U, 'k--', 'LineWidth', 2);
xlabel('$t \ (s)$','Interpreter','latex');
ylabel('$u(t)$','Interpreter','latex');
title('Control Input Over Time');
legend({'$u$', '$u_{ref}$'}, 'Interpreter','latex');
grid on; set(gca,'FontSize',25);

subplot(1,2,1);
stairs(k, X_sim(1:end-1,1), 'b', 'LineWidth', 4); hold on;
% stairs(k, X(1:end-1,1), 'k--', 'LineWidth', 2);
stairs(k, X_sim(1:end-1,2), 'g', 'LineWidth', 4);
% stairs(k, X(1:end-1,2), 'k--', 'LineWidth', 2);
xlabel('$t \ (s)$','Interpreter','latex');
ylabel('$q_0(t),q_1(t)$','Interpreter','latex');
title('State Evolution');
legend({'$q_1$', '$q_{ref,1}$', '$q_2$', '$q_{ref,2}$'}, 'Interpreter','latex');
grid on; set(gca,'FontSize',25);

% Cost plot
figure;
plot(ddp.total_costs, 'b', 'LineWidth', 2);
xlabel('Iteration (k)');
ylabel('Total Cost');
grid on;

%% 
% Robot visu
data = readmatrix(data_path('trajectory.csv'));
prop.dt = 0.01;
% % Extract state and control
X_sim = data(:, 2:6);  % q1, q2, q1d, q2d
U_sim = data(:, end);    % control input
prop.E = 1
prop.title = "SIP iLQR E=" + prop.E + "Pa";
prop.video_filename = "iLQR_SIP_" + prop.E + "Pa";
plot_robot(X_sim, prop,1:500);

%% === Helper Function: Derivatives ===


function [fx, fu] = compute_derivatives(x, u, prop)
    dt = prop.dt; ndof = prop.ndof;
    q = x(1:ndof); qd = x(ndof+1:end);

    xd = dynamicsSIP(x, u, prop);
    qdd = xd(ndof+1:end);
    [fx,fu]=dynamicsGradientSIP(q,qd,qdd,u,prop);
end


% function [fx, fu] = compute_derivatives(x, u, prop)
%     dt = prop.dt; ndof = prop.ndof;
%     q = x(1:ndof); qd = x(ndof+1:end);
% 
%     if prop.analytical == 0
%         [dFD_dq, dFD_dqd] = dynamicsGradientSIPNum(x, u, prop);
%         dFD_du = dFD_du_SIP(x, u, prop);
%     else
%         xd = dynamicsSIP(x, u, prop);
%         qdd = xd(ndof+1:end);
%         [dFD_dq, dFD_dqd, dFD_du] = dynamicsGradientSIP(q, qd, qdd, u, prop);
%     end
% 
%     fx = eye(ndof*2) + dt * [zeros(ndof), eye(ndof); dFD_dq, dFD_dqd];
%     fu = [zeros(ndof,1); dt * dFD_du];
% end
