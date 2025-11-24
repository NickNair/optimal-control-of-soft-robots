function [positions,Xpatch,Ypatch,Zpatch,g] = FK(q,prop)
%% FK - Compute Forward Kinematics for a Soft Robot
% Description:
% This function computes the forward kinematics (FK) of a soft robot
% along its central axis using the Magnus expansion for spatial discretization.
%
% Inputs:
%   q    - Generalized coordinates (array representing robot configuration)
%   prop - Properties of the soft robot
% Outputs:
%   positions - An array of positions along the central axis of the soft robot
%               at intervals [0, h, 2h, ..., ns*h].
%
% The forward kinematics computation includes affine curvature modeling 
% and uses a monomial basis to approximate the robot's deformation.

%% Parameters
% Length of the soft robot
L = prop.L;

% Spatial discretization step size
h = prop.h;

% Strain Basis 

% Reference strain for the robot

% Initialize material coordinate (X) range and number of segments
X = 0;  % Initial material coordinate
ns = floor(L / h);  % Number of segments

% Initialize positions matrix
[Xs, Ws, np] = GaussQuadrature(200);
ns=np;
% Stores the positions at intervals [0, h, 2h, ..., ns*h].
positions = zeros(4, ns+2);

% Initial position at the origin
positions(:, 1) = [0; 0; 0; 1];

% Initial transformation matrix (identity matrix)
g = prop.g_X_init;

q_rigid = q(1);
q_soft  = q(2:3);

xi_rigid = prop.B_joint*q_rigid + prop.xistar_joint
[g_h, T_h, Tdot_h] = exp_map_T_map_d(xi_rigid,xi_rigid);
g = g * g_h;

r = prop.r_rigid;
    % hold on;
theta = linspace(0,2*pi,10);
x     = zeros(1,10);
y     = r*sin(theta);
z     = r*cos(theta);
pos_here   = g*[x;y;z;ones(1,10)];

x_here   = pos_here(1,:);
y_here   = pos_here(2,:);
z_here   = pos_here(3,:);

Xpatch(:,1) = x_here';
Ypatch(:,1) = y_here';
Zpatch(:,1) = z_here';


g_tran= [eye(3),[prop.Lrigid;0;0];[0 0 0 1]];
g = g * g_tran;
% g_next = eye(4);
%     g_next(:,1) = [0; 0; 1; 0];
%     g_next(:,3) = [1; 0; 0; 0];
% 
%     g    = g*g_next;
r = prop.r_rigid;
    % hold on;
theta = linspace(0,2*pi,10);
x     = zeros(1,10);
y     = r*sin(theta);
z     = r*cos(theta);
pos_here   = g*[x;y;z;ones(1,10)];

x_here   = pos_here(1,:);
y_here   = pos_here(2,:);
z_here   = pos_here(3,:);

Xpatch(:,2) = x_here';
Ypatch(:,2) = y_here';
Zpatch(:,2) = z_here';

% g_rot = [0, 0, -1, 0;
%      0, 1, 0, 0;
%     1, 0, 0, 0;
%      0, 0, 0, 1];

g = g ;

r = prop.r;
    % hold on;
theta = linspace(0,2*pi,10);
x     = zeros(1,10);
y     = r*sin(theta);
z     = r*cos(theta);
pos_here   = g*[x;y;z;ones(1,10)];

x_here   = pos_here(1,:);
y_here   = pos_here(2,:);
z_here   = pos_here(3,:);

Xpatch(:,3) = x_here';
Ypatch(:,3) = y_here';
Zpatch(:,3) = z_here';





%% Forward Kinematics Calculation
% Loop over each segment to compute positions along the robot's axis
for i = 2:ns
    h = Xs(i) - Xs(i-1); % Interval length
    X = Xs(i-1);
    % Compute Magnus expansion
    prop.B = prop.B_soft;
    prop.xi_star = prop.xi_star_soft;
    [omega, omegad, Z_h] = Magnus(h, X , prop, q_soft, q_soft);

    % Compute exponential map and tangent map
    [g_h, T_h, Tdot_h] = exp_map_T_map_d(omega, omega);

    % Update configuration and twist
    g = g * g_h;

    % Calculate position relative to the origin
    positions(:, i) = g * positions(:, 1);
    X = X+h;

    r = prop.r;
    % hold on;
    theta = linspace(0,2*pi,10);
    x     = zeros(1,10);
    y     = r*sin(theta);
    z     = r*cos(theta);
    pos_here   = g*[x;y;z;ones(1,10)];
    
    
    x_here   = pos_here(1,:);
    y_here   = pos_here(2,:);
    z_here   = pos_here(3,:);
    
    Xpatch(:,2+i) = x_here';
    Ypatch(:,2+i) = y_here';
    Zpatch(:,2+i) = z_here';

end

end