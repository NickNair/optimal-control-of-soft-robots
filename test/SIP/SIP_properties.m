% properties of SIP

clear;
clc;
close all;
addpath("utils/gvs/");

%% Properties for 2D GVS Model
% Initialize parameters for a 2D soft robot configuration

% Define physical properties of the robot
prop.L = 1;  % Total length of the soft robot
% prop.B = @(X) [0 0 ; 1 X; zeros(4, 2)];  % Basis function for curvature modeling
prop.B = @(X) [1, 0, 0, 0, 0, 0;
                0, 1, X, 0, 0, 0;
                0, 0, 0, 1, X, X^2;
                zeros(3, 6)];  % Basis function for 3D curvature modeling
prop.ndof = 6;
prop.h = 0.01;  % Spatial discretization step size
prop.xi_star = [0; 0; 0; 1; 0; 0];  % Reference strain (desired strain)
prop.g_X_init = eye(4);  % Initial transformation matrix (identity matrix)
prop.g_X_init(:,1) = [0 ; 0 ; 1 ; 0 ];
prop.g_X_init(:,3) = [-1 ; 0 ; 0  ; 0];

% Material properties
prop.E = 1e6;  % Young's modulus (elasticity)
prop.v = 0.5;  % Poisson's ratio
prop.G = prop.E/(2*(1+prop.v));  % Shear modulus (rigidity)
prop.r = 0.03;
Jy = (pi/4)*prop.r^4;
Jz = Jy;
Jx = Jy + Jz;
A  = pi*prop.r^2;
prop.M_bar = 1e3 * diag([Jx, Jy,Jz, A, A ,A]);  % Screw inertia density matrix
prop.Sigma = diag([prop.G*Jx, prop.E*Jy, prop.E*Jz, A*prop.E, A*prop.G, A*prop.G]);
prop.Upsilon = 1e4 * diag([Jx, 3*Jy, 3*Jz, 3*A, A, A]);
prop.K = computeK(prop);  % Stiffness matrix
prop.D = computeD(prop);  % Damping matrix
prop.G_bar = [0; 0; 0; 0; 0; -9.81];  % External load (gravity vector)
prop.dist=0;
save("case_e.mat","prop");