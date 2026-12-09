% Script to Test Dynamics of GVS Model       %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This script simulates the dynamics of a Geometrically Variable Soft (GVS) model
% in 2D and visualizes its shape using forward kinematics (FK).

clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('SIP');


%% 
% addpath("models/SIP/utils");
% Load CSV data
% Load the CSV file
data = csvread(data_path('one_sample_data.csv'), 1, 0);  % Skip header

num_frames = size(data, 1);
p_targets_all = zeros(3, 4, num_frames);
g_all = zeros(4, 4, num_frames);

for i = 1:num_frames
    p_targets = reshape(data(i, 1:12), [3, 4]);
    g = reshape(data(i, 13:end), [4, 4]);

    p_targets_all(:, :, i) = p_targets;
    g_all(:, :, i) = g;
end
%%
% Visualize the first frame
frame_id = 100;
p = p_targets_all(:, :, frame_id);
g = g_all(:, :, frame_id)';

% figure;
% hold on; 
% plot3(p(1,:), p(2,:), p(3,:), 'ko', 'MarkerSize', 8, 'LineWidth', 2); hold on;
% text(p(1,:), p(2,:), p(3,:), {'m0','m1','m2','m3'}, 'FontSize', 12);
% 
% origin = g(1:3, 4);
% Rmat = g(1:3, 1:3);
% quiver3(origin(1), origin(2), origin(3), Rmat(1,1), Rmat(2,1), Rmat(3,1), 0.1, 'r', 'LineWidth', 2);
% quiver3(origin(1), origin(2), origin(3), Rmat(1,2), Rmat(2,2), Rmat(3,2), 0.1, 'g', 'LineWidth', 2);
% quiver3(origin(1), origin(2), origin(3), Rmat(1,3), Rmat(2,3), Rmat(3,3), 0.1, 'b', 'LineWidth', 2);
% 
% xlabel('X'); ylabel('Y'); zlabel('Z');
% title(['Frame ' num2str(frame_id)]);
% grid on; axis equal; view(3);
g_init = g
%% Properties for GVS Model
prop.analytical = 0;

prop.L = 1.80;  % Total length of the soft robot
prop.B = @(X) [0 0   0 0; 
                    1 X  0 0;
                    0 0  1 X
                    zeros(3,4)];  
% prop.B_joint = [ 0 1 0 0 0 0]';
prop.ndof = 4;
prop.h = 0.01;  % Spatial discretization step size
prop.xi_star= [0; 0; 0; 1; 0; 0];
prop.xistar_joint = [0; 0; 0; 0; 0; 0];
prop.g_X_init = eye(4);
prop.g_X_init(:,1) = [0; 1; 0; 0];
prop.g_X_init(:,2) = [-1; 0; 0; 0];
prop.g_X_init(1:3,4) = g_init(1:3,4);
% prop.g_X_init = g_init;
% prop.g_X_init = g_init * prop.g_X_init;
% Material properties
prop.E = 1e6;  % Young's modulus
prop.v = 0.5;  % Poisson's ratio
prop.G = prop.E / (2 * (1 + prop.v));  % Shear modulus
prop.r = 0.03;
Jy = (pi/4) * prop.r^4;
Jz = Jy;
Jx = Jy + Jz;
A = pi * prop.r^2;
prop.M_bar = 5e2 * diag([Jx, Jy, Jz, A, A, A]);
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

th2 = linspace(0, 2*pi,10)
ys =  linspace(-.5, .5,10)
figure('Position', [100, 100, 1200, 800]) 
writerObj = VideoWriter("MarkerSize");
writerObj.FrameRate = 6;
open(writerObj);
for i=1:1:247
        
        
        target_indices = [9 12 15 18];        % Gauss point 4 and 7
        % theta = pi/4;
        % theta2 = pi/2 - pi/8;
        % theta2 = th2(i);
        % theta = th2(i)-pi/32;
        % 
        r =  0.75;
        r1 = 0.55;
        r0 = 0.25;
        % p_targets = [r0*sin(theta2) 0.0 r0*cos(theta2) ; r1*sin(theta) 0.0 r1*cos(theta) ;r*sin(theta2) 0.0 r*cos(theta2)]; % Example: 2 points along the body
        % p_targets = [r*sin(theta2)*sin(theta2)  r*cos(theta2) r*sin(theta2)*cos(theta2)]; % Example: 2 points along the body
        frame_id = i
        p = p_targets_all(:, :, frame_id);
        g = g_all(:, :, frame_id)';
        

        p_targets_ = p';

        

        g_X_init = eye(4);
        g_X_init(:,1) = [0; 1; 0; 0];
        g_X_init(:,2) = [-1; 0; 0; 0];

        
        prop.g_X_init= g_X_init;
        prop.g_X_init(1:3,4) = g(1:3,4) ;


        prop.g_X_init = g *  g_X_init;

        origin = prop.g_X_init(1:3, 4);
        Rmat = prop.g_X_init(1:3, 1:3);
        quiver3(origin(1), origin(2), origin(3), Rmat(1,1), Rmat(2,1), Rmat(3,1), 0.1, 'r', 'LineWidth', 2);
        quiver3(origin(1), origin(2), origin(3), Rmat(1,2), Rmat(2,2), Rmat(3,2), 0.1, 'g', 'LineWidth', 2);
        quiver3(origin(1), origin(2), origin(3), Rmat(1,3), Rmat(2,3), Rmat(3,3), 0.1, 'b', 'LineWidth', 2);
        hold on;

        % g_ = g ;
        % eul = rotm2eul(g_(1:3,1:3), 'XYZ');     % radians
        q0 = rand(prop.ndof, 1);
        % q0(1) = 0;




        
        
        [q_sol, err] = InverseKinematicsSolver(q0, p_targets_, target_indices, prop, 5000, 1e-4);
        prop.dt = 0.01;
        prop.title = "RSIP iLQR E=" + prop.E + "Pa";
        prop.video_filename = "RSIP" + prop.E + "Pa";
        prop.video = 0;
        plot_robot(q_sol', prop, 1);
           view([-2 -1 1]);  % Looking along +Y axis


        hold on;
        plot3(p(1,:), p(2,:), p(3,:), 'ko', 'MarkerSize', 8, 'LineWidth', 2); hold on;
        text(p(1,:), p(2,:), p(3,:), {'m0','m1','m2','m3'}, 'FontSize', 12);
        hold off;
        M = getframe(gcf);  % Capture the frame for animation
        writeVideo(writerObj, M);
end 
close(writerObj);
