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

prop.k = 1;  % prop.E * Jy 

prop.m = 1 ; % prop.E * Jy 


prop.B = @(X) [0 0; 1 X; zeros(4, 2)]; % Curvature basis function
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
prop.damping_coef = 1e4 ;  % material damping coefﬁcient of 10^4 Pa.s

% Geometry and mass/inertia
prop.r = 0.05;
Jy = (pi/4)*prop.r^4;
Jz = Jy; Jx = Jy + Jz;
A = pi*prop.r^2;

prop.mass_density = prop.m / (pi * prop.r^2 * prop.L) ;
prop.M_bar = prop.mass_density * diag([Jx, Jy, Jz, A, A, A]);

% prop.Sigma = diag([prop.G*Jx, prop.E*Jy, prop.E*Jz, A*prop.E, A*prop.G, A*prop.G]);
% prop.Upsilon = 1e4 * diag([Jx, 3*Jy, 3*Jz, 3*A, A, A]);

% System matrices
% prop.K = computeK(prop);
% prop.D = computeD(prop);

prop.K = prop.k * [ prop.L     prop.L^2/2;
                    prop.L^2/2 prop.L^3/3 ];
prop.D = 3 * prop.damping_coef * Jy * [ prop.L     prop.L^2/2;
                                        prop.L^2/2 prop.L^3/3 ];
% prop.D = 
prop.G_bar = [0; 0; 0; 0; 0; -9.81];  % Gravity vector
%% === Equilibrium Calculation & Visualization ===

q_eq_0 = [8; -6];  % Initial guess
q_eq = fsolve(@(q) equilibrium_nonzero_tau(q, 0, prop), q_eq_0);  % Solve equilibrium


H    = [1 1/2 ; 1/2 1/3];
Hinv  = [4 -6; -6 12];

[points,~,~,~,~] = FK(q_eq , prop);  % Forward kinematics

% Plot configuration
plot(points(1, :), points(3, :), 'LineWidth', 4);
axis equal; grid on;
xlim([-1 1]); ylim([-1 1]);
prop.qeq = q_eq;

%% === Partial Feedback Linearization Setup ===

N  = 2000;
Nx = 4;
Nu = 1;

H    = [1 1/2 ; 1/2 1/3];
Hinv  = [4 -6; -6 12];


prop.xinit =  [ prop.qeq ;zeros(prop.ndof,1)];
prop.dt    = 0.01; 
fd = @(x, u) x + prop.dt * dynamicsSIP(x, u, prop);

% [t, y] = ode45(@(t, x) dynamicsSIP(x, 0 ,prop), 0:100, [pi/4;-pi/4;0;0]);

%% === Choosing the gains ===

ndof = prop.ndof;
f   = nonCollocatedClosedLoop([0;0;0;0] ,0,prop);
FD  = f(ndof+1:end);
eps = 1e-4;

dFD_dq  = zeros(ndof,ndof);
dFD_dqd = zeros(ndof,ndof);

for i=1:ndof
    dir = zeros(2*ndof,1);
    dir(i) = 1 ;
    f = nonCollocatedClosedLoop([0;0;0;0] + eps*dir,0,prop) ;
    FD_eps  = f(ndof+1:end);
    dFD_dq(:,i) = (FD_eps- FD)/eps;
    dir = zeros(2*ndof,1);
    dir(ndof+ i) = 1 ;
    f = nonCollocatedClosedLoop([0;0;0;0] + eps*dir,0,prop) ;
    FD_eps  = f(ndof+1:end);
    dFD_dqd(:,i) = (FD_eps- FD)/eps;

    f = nonCollocatedClosedLoop([0;0;0;0],eps,prop) ;
    FD_eps  = f(ndof+1:end);
    dFD_du = (FD_eps- FD)/eps;
end

A_lin = [ 0 0 1 0; 
          0 0 0 1; 
          dFD_dq dFD_dqd];
B_lin  = [0;0;dFD_du];

[prop.K_gain,~,~] = lqr(A_lin,B_lin,1e3*eye(4),1);

%% === Closed-Loop Simulation ===

clc; close all;
X_sim = zeros(N+1, Nx);
U_sim = zeros(N, Nu);
X_sim(1,:) = prop.xinit;

for i = 1:N
    
    U_sim(i) = noncollocatedPFLController(X_sim(i,:)',prop);
    X_sim(i+1,:) = (fd(X_sim(i,:)', U_sim(i)))';
end
%%
% Plot Control & States
k = prop.dt*(1:N);

figure;
subplot(1,2,2);
stairs(k, U_sim, 'LineWidth', 4);
xlabel('$t \ (s)$','Interpreter','latex');
ylabel('$u(t)$','Interpreter','latex');
title('Control Input Over Time');
legend({'$u$'}, 'Interpreter','latex');
grid on; set(gca,'FontSize',25);

subplot(1,2,1);
stairs(k, X_sim(1:end-1,1), 'b', 'LineWidth', 4); hold on;
stairs(k, X_sim(1:end-1,2), 'g', 'LineWidth', 4);
xlabel('$t \ (s)$','Interpreter','latex');
ylabel('$q_0(t),q_1(t)$','Interpreter','latex');
title('State Evolution');
legend({'$q_1$', '$q_2$'}, 'Interpreter','latex');
grid on; set(gca,'FontSize',25);

%% 
% Robot visualization
prop.title = "SIP iLQR E=" + prop.E + "Pa";
prop.video_filename = "iLQR_" + prop.E + "Pa";
plot_robot(X_sim, prop);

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
