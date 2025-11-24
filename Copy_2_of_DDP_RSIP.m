%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Script to Test Dynamics of GVS Model       %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This script simulates the dynamics of a Geometrically Variable Soft (GVS) model
% in 2D and visualizes its shape using forward kinematics (FK).

clear; clc; close all;
addpath("models/ClosedSIP/");
addpath("models/ClosedSIP/gvs/");
addpath("models/ClosedSIP/utils/");
addpath("controllers/");
% addpath("models/SIP/utils");

%% Properties for GVS Model
prop.analytical = 0;

prop.L = 1;  % Total length of the soft robot
prop.B_soft = @(X) [0 0; 
                    1 X; 
                    0 0; 
                    0 0;
                    zeros(2,2)];  
prop.B_joint = [ 0 0 0 1 0 0;
                 0 0 0 0 0 1 ]';
prop.B_joint2 = [ 0 0 0 1 0 0;
                 0 0 0 0 0 1 ]';
prop.ndof = 6;
prop.h = 0.01;  % Spatial discretization step size
prop.xi_star_soft = [0; 0; 0; 1; 0; 0];
prop.xistar_joint = [0; 0; 0; 0; 0; 0];
prop.g_X_init = eye(4);
% prop.g_X_init(:,1) = [0; 0; 1; 0];
% prop.g_X_init(:,3) = [-1; 0; 0; 0];
% Material properties
prop.E = 1e6;  % Young's modulus
prop.v = 0.5;  % Poisson's ratio
prop.G = prop.E / (2 * (1 + prop.v));  % Shear modulus
prop.r = 0.03;
Jy = (pi/4) * prop.r^4;
Jz = Jy;
Jx = Jy + Jz;
A = pi * prop.r^2;
prop.M_bar = 1e3 * diag([Jx, Jy, Jz, A, A, A]);
prop.Sigma = diag([prop.G*Jx, prop.E*Jy, prop.E*Jz, A*prop.E, A*prop.G, A*prop.G]);
prop.Upsilon = 1e4 * diag([Jx, 3*Jy, 3*Jz, 3*A, A, A]);
prop.K = computeK(prop);
prop.D = computeD(prop);
prop.G_bar = [0; 0; 0; 0; 0; -9.81];
% prop.G_bar = [0; 0; 0; 0; 0; 0];

prop.xinit = zeros(prop.ndof * 2, 1);
% prop.xinit =    [-0.0000
%                 1.5708;
%                 0.0000;
%                 0.0000;
%                -0.0000; zeros(5,1)];
prop.qinit = zeros(prop.ndof, 1);

%%
q_eq_0 = [0 ;-11;0;0;0;0];  % Initial guess
q_eq = fsolve(@(q_u) equilibrium_nonzero_tau(q_u(1:6), q_u(7:end), prop), [q_eq_0;18;18]);  % Solve equilibrium


%% === DDP Setup ===

prop.dt = 0.01;
ddp.Nx = prop.ndof * 2;
ddp.Nu = 2;
ddp.N = round(10 / prop.dt);
Nx = ddp.Nx; Nu = ddp.Nu; N = ddp.N;

% Initial states
ddp.xinit = zeros(1,12);
ddp.x0 = ddp.xinit;
ddp.x_goal = zeros(N+1, Nx);
for i=1:N+1
   ddp.x_goal(i,:) =zeros(1,12);
end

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
    0.5 * eye(12), ...
    eye(2), ...
    1e5* blkdiag(10*eye(6),eye(6)), ...
    ddp.x_goal, ...
    zeros(N, Nu), ...
    0);

% Hx = [ H zeros(2,2); zeros(2,2) H ] ;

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

fd = @(x, u) x + prop.dt * dynamicsRSIP(x, u, prop);
derivatives = @(x, u) compute_derivatives(x, u, prop);

% Solve DDP
ddp.use_ddp = 0;
tic;
[X, U, ddp] = DDPsolver(fd, derivatives, cost, ddp);
toc;

%% === Closed-Loop Simulation ===

N=1000;
X_sim = zeros(N+1, 12);
prop.dt = 0.01;
U_sim = zeros(N, 1);
X_sim(1,:) = [q_eq(1:6)' zeros(1,6)];
fd = @(x, u) x + prop.dt * dynamicsRSIP(x, u, prop);

for i = 1:N
    
    % U_ = U(i,:);
    U_(2) = q_eq(end);
    U_(1) =  q_eq(end-1);
    % U_(2) = U_(2)+10;
    X_sim(i+1,:) = (fd(X_sim(i,:)', U_ ))';
end

% Plot Control & States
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
% Robot visualization
prop.dt = 0.01;
prop.title = "RSIP iLQR E=" + prop.E + "Pa";
prop.video_filename = "bi_manual";
timestep = [1 100 150 300]
prop.video = 1;
plot_robot(X_sim, prop, 1:N);

%% === Helper Function: Derivatives ===

function [fx, fu] = compute_derivatives(x, u, prop)
    dt = prop.dt; ndof = prop.ndof;
    q = x(1:ndof); qd = x(ndof+1:end);

    if prop.analytical == 0
        [dFD_dq, dFD_dqd,dFD_du] = dynamicsGradientSIPNum(x, u, prop);
    else
        xd = dynamicsSIP(x, u, prop);
        qdd = xd(ndof+1:end);
        [dFD_dq, dFD_dqd, dFD_du] = dynamicsGradientSIP(q, qd, qdd, u, prop);
    end

    fx = eye(ndof*2) + dt * [zeros(ndof), eye(ndof); dFD_dq, dFD_dqd];
    fu = [zeros(ndof,2); dt * dFD_du];
end



%% Solve the dynamics using numerical integration
% tspan = 0:0.01:5;
% options = odeset('RelTol', 1e-3, 'AbsTol', 1e-6);
% tic
% [t, y] = ode45(@(t, x) dynamicsRSIP(t, x, prop), tspan, prop.xinit, options);
% toc

%% Visualization
% figure;
% % Visualize the dynamic evolution of the robot
% writerObj = VideoWriter('RSIP.avi');
% writerObj.FrameRate = 30;
% open(writerObj);
% tip_pos_err = zeros(length(y), 1);
% for i = 1:length(y)
%     points = FK(y(i, 1:(3 + prop.ndof))', prop);
%     plot(points(1, :), points(3, :), 'LineWidth', 150 * prop.r);
%     hold off;
%     title("Time:" + (0.01 * i));
%     axis equal;
%     xlim([-1 1]); ylim([-1 1]); zlim([-1 1]);
%     legend(["Nikhil Sim", "SoroSim"]);
%     xlabel("X-axis"); ylabel("Y-axis"); zlabel("Z-axis");
%     grid on;
%     M(i) = getframe(gcf);
%     writeVideo(writerObj, M(i));
% end
% close(writerObj);
% 
% %% Plot Tip Position Error
% figure;
% subplot(1, 2, 1);
% plot(t, tip_pos_err, 'LineWidth', 2);
% title("Tip Position Error |x_{Nsim} - x_{Sorosim}|");
% xlabel("time (t)"); ylabel("|x_{Nsim} - x_{Sorosim}|");
% grid on;
% 
% %% Static Equilibrium Configuration
% q_intit = rand(5,1);
% q_intit = [2.1707
%    -0.1073;
%     2.1707;
%     0.0000;
%    -0.0000];
% q_eq = fsolve(@(q) equilibrium(q, prop), q_intit);
% subplot(1, 2, 2);
% points = FK(q_eq, prop);
% plot(points(1, :), points(3, :), 'LineWidth', 4);
% hold on;
% plot(points_eq(1, :), points_eq(3, :), 'LineWidth', 4);
% axis equal;
% legend(["Nikhil Sim", "SoroSim"]);
% grid on;
% xlim([-1 1]); ylim([-1 1]);