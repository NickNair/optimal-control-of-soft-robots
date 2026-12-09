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
prop.E = 0.8*(pi/2)*1e6;                  % Young's modulus
prop.v = 0.5;                  % Poisson’s ratio
prop.G = prop.E / (2*(1 + prop.v));  % Shear modulus

% Geometry and mass/inertia
prop.r = 0.03;
Jy = (pi/4)*prop.r^4;
Jz = Jy; Jx = Jy + Jz;
A = pi*prop.r^2;
prop.M_bar = 5e2 * diag([Jx, Jy, Jz, A, A, A]);
prop.Sigma = diag([prop.G*Jx, prop.E*Jy, prop.E*Jz, A*prop.E, A*prop.G, A*prop.G]);
% normally it's 1e4
prop.Upsilon = 0.5 * 1e5 * diag([Jx, 3*Jy, 3*Jz, 3*A, A, A]);

% System matrices
prop.K = computeK(prop);
prop.D = computeD(prop);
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


prop.xinit =  [ pi/2; -pi/3 ;zeros(prop.ndof,1)];
prop.dt    = 0.01; 
fd = @(x, u) x + prop.dt * dynamicsSIP(x, u, prop);


%% == Initializing ESC =====

% get exp for potential energy 

syms q0 q1

v = 1;

m = A * 1e3;
g = 9.81;

q = [q0;q1];

th0 = 4*q0 - 6*q1;
th1 = -6*q0 + 12*q1;

% Define Fresnel S and C (symbolically)
S = @(w) fresnels(w);
C = @(w) fresnelc(w);

% Define intermediate expressions
arg1 = (th0 + v*th1) / sqrt(pi*th1);
arg0 = th0 / sqrt(pi*th1);

cos_term = cos(th0^2 / (2*th1));
sin_term = sin(th0^2 / (2*th1));
scale = sqrt(pi/th1);

y = ( cos_term * scale * ( C(arg1) - C(arg0) ) + ...
            sin_term * scale * ( S(arg1) - S(arg0) ) );

Vg_0 = m * g * double(simplify(subs(y, [q0, q1], [1e-17, 0]))) ;

Vg = -Vg_0 + m * g * y + 0.5 * q' * Hinv * prop.K * Hinv * q ;


dVg_dqa = simplify( gradient(Vg,q0 ) );

dVg_dqa = simplify(subs(dVg_dqa, q1, 0));

prop.Kp = 20;
prop.Kd = 0.005;
prop.alpha  = 4;
prop.alphad = 0.5;
prop.rho = 50;
prop.rhod = 10;

u_PD_plus = @(x) double(subs(dVg_dqa,q0,x(1))) - 50 * x(1) -    prop.Kd * x(3);

u_PD = @(x) - 15 * x(1) - prop.Kd * x(3);

u_sat = @(x) - prop.alpha * tanh(prop.rho*x(1))-prop.alphad * tanh(prop.rhod*x(3)) ;



%% === Closed-Loop Simulation ===

[t, X_sim_PD] = ode45(@(t, x) dynamicsSIP(x,  u_PD(blkdiag(H,H) *x) ,prop), 0:prop.dt:prop.dt*N, [pi/4;-pi/3;0;0]);

[t, X_sim_plus] = ode45(@(t, x) dynamicsSIP(x,  ESC(x,prop) ,prop), 0:prop.dt:prop.dt*N, [pi/4;-pi/3;0;0]);


[t, X_sim_sat] = ode45(@(t, x) dynamicsSIP(x,  u_sat(blkdiag(H,H) *x) ,prop), 0:prop.dt:prop.dt*N, [pi/4;-pi/3;0;0]);

%%
% Time vector
t_vec = 0:prop.dt:prop.dt*N;

% Initialize control arrays
u_PD_array = zeros(length(t_vec),1);
u_plus_array = zeros(length(t_vec),1);
u_sat_array = zeros(length(t_vec),1);

% Evaluate control inputs at each time step
for k = 1:length(t_vec)
    x_PD = X_sim_PD(k,:)';
    x_plus = X_sim_plus(k,:)';
    x_sat = X_sim_sat(k,:)';
    
    u_PD_array(k)   = u_PD(blkdiag(H,H) * x_PD);
    u_plus_array(k) = u_PD_plus(blkdiag(H,H) * x_plus);
    u_sat_array(k)  = u_sat(blkdiag(H,H) * x_sat);
end

% Set default text interpreter to LaTeX
set(groot, 'defaultAxesTickLabelInterpreter','latex'); 
set(groot, 'defaultLegendInterpreter','latex');
set(groot, 'defaultTextInterpreter','latex');
set(groot, 'defaultAxesFontSize',16); % Increase font size

% Plot states
figure;
subplot(1,2,1)
plot(t_vec, X_sim_PD(:,1), 'r', 'LineWidth', 2); hold on;
plot(t_vec, X_sim_plus(:,1), 'g', 'LineWidth', 2);
plot(t_vec, X_sim_sat(:,1), 'b', 'LineWidth', 2);
grid on;
ylabel('$q_1$','Interpreter','latex');

hold on;
plot(t_vec, X_sim_PD(:,2), 'r', 'LineWidth', 2); hold on;
plot(t_vec, X_sim_plus(:,2), 'g', 'LineWidth',2); 
plot(t_vec, X_sim_sat(:,2), 'b', 'LineWidth',2);
grid on;
ylabel('$q_1$,$q_2$','Interpreter','latex');
legend({'PD', 'PD+', 'Saturated PD'}, 'Location', 'Best');
title('State $q_1$,$q_2$ evolution','Interpreter','latex');


xlabel('Time [s]','Interpreter','latex');

sgtitle('State Evolution for Different Controllers','Interpreter','latex');

% New figure for control inputs
subplot(1,2,2)
plot(t_vec, u_PD_array, 'r', 'LineWidth', 2); hold on;
plot(t_vec, u_plus_array, 'g', 'LineWidth',2);
plot(t_vec, u_sat_array, 'b', 'LineWidth', 2);
grid on;
xlabel('Time [s]','Interpreter','latex');
ylabel('Control input $u$','Interpreter','latex');
title('Control Input Evolution','Interpreter','latex');
legend({'PD', 'PD+', 'Saturated PD'}, 'Location', 'Best');

%% 
% Robot visualization
prop.title = "SIP iLQR E=" + prop.E + "Pa";
prop.video_filename = "iLQR_" + prop.E + "Pa";
plot_robot(X_sim_sat, prop);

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
