%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Script to Test Dynamics of GVS Model       %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This script simulates the dynamics of a Geometrically Variable Soft (GVS) model
% in 2D and visualizes its shape using forward kinematics (FK).

clear; clc; close all;
clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('RSIP');

%% Properties for GVS Model
prop.L = 1;  % Total length of the soft robot
prop.B_soft = @(X) [0 0; 1 X; zeros(4, 2)];  
prop.B_joint = [eye(3,3); zeros(3,3)];
prop.ndof = 5;
prop.h = 0.01;  % Spatial discretization step size
prop.xi_star_soft = [0; 0; 0; 1; 0; 0];
prop.xistar_joint = [0; 0; 0; 0; 0; 0];
prop.g_X_init = eye(4);  % Initial transformation matrix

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

prop.xinit = zeros(prop.ndof * 2, 1);
% prop.xinit =    [-0.0000
%                 1.5708;
%                 0.0000;
%                 0.0000;
%                -0.0000; zeros(5,1)];
prop.qinit = zeros(prop.ndof, 1);

%% Solve the dynamics using numerical integration
tspan = 0:0.01:5;
options = odeset('RelTol', 1e-3, 'AbsTol', 1e-6);
tic
[t, y] = ode45(@(t, x) dynamics(t, x, prop), tspan, prop.xinit, options);
toc

%% Visualization
figure;
% Visualize the dynamic evolution of the robot
writerObj = VideoWriter('RSIP.avi');
writerObj.FrameRate = 30;
open(writerObj);
tip_pos_err = zeros(length(y), 1);
for i = 1:length(y)
    points = FK(y(i, 1:(3 + prop.ndof))', prop);
    points2 = points_time{i};
    plot(points(1, :), points(3, :), 'LineWidth', 150 * prop.r);
    hold on;
    plot(points2(1, :), points2(3, :), 'LineWidth', 100 * prop.r, 'Color', 'r');
    hold off;
    tip_pos_err(i) = norm(points2(:, end) - points(:, end));
    title("Time:" + (0.01 * i));
    axis equal;
    xlim([-1 1]); ylim([-1 1]); zlim([-1 1]);
    legend(["Nikhil Sim", "SoroSim"]);
    xlabel("X-axis"); ylabel("Y-axis"); zlabel("Z-axis");
    grid on;
    M(i) = getframe(gcf);
    writeVideo(writerObj, M(i));
end
close(writerObj);

%% Plot Tip Position Error
figure;
subplot(1, 2, 1);
plot(t, tip_pos_err, 'LineWidth', 2);
title("Tip Position Error |x_{Nsim} - x_{Sorosim}|");
xlabel("time (t)"); ylabel("|x_{Nsim} - x_{Sorosim}|");
grid on;

%% Static Equilibrium Configuration
q_intit = rand(5,1);
q_intit = [2.1707
   -0.1073;
    2.1707;
    0.0000;
   -0.0000];
q_eq = fsolve(@(q) equilibrium(q, prop), q_intit);
subplot(1, 2, 2);
points = FK(q_eq, prop);
plot(points(1, :), points(3, :), 'LineWidth', 4);
hold on;
plot(points_eq(1, :), points_eq(3, :), 'LineWidth', 4);
axis equal;
legend(["Nikhil Sim", "SoroSim"]);
grid on;
xlim([-1 1]); ylim([-1 1]);
