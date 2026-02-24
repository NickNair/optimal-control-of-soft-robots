function [positions,Xpatch,Ypatch,Zpatch,g,V_world,V_world_2,F_local] = FK(q,prop)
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
positions = zeros(4, ns);

% Initial position at the origin
positions(:, 1) = [0; 0; 0; 1];

% Initial transformation matrix (identity matrix)
g = prop.g_X_init;

q_rigid = q(1:2);
q_soft  = q(3:4);

xi_rigid = prop.B_joint*q_rigid + prop.xistar_joint
[g_h, T_h, Tdot_h] = exp_map_T_map_d(xi_rigid,xi_rigid);
g = g * g_h;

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

Xpatch(:,1) = x_here';
Ypatch(:,1) = y_here';
Zpatch(:,1) = z_here';


%% ───────────  geometry parameters  ───────────
%% ───────────── 1.  Geometry parameters  ─────────────
% Palm (short bar)
L_palm = 0.06;    % length (x)
W_palm = 0.060;   % width  (y)
T_palm = 0.005;   % thickness (z)

% Jaws (fingers)
H_jaw  = 0.030;   % length (z)
T_jaw  = 0.004;   % thickness (x)
W_jaw  = W_palm;

% Handle (tiny nub sticking out back)
L_handle = 0.050;  % length (y)
T_handle = 0.04;  % thickness (x)
H_handle = 0.004;  % thickness (z)

%% ───── 2. Cuboid vertex generator ─────
cuboid = @(dx,dy,dz,x0,y0,z0) [ ...
    x0-dx/2, y0-dy/2, z0-dz/2;  x0+dx/2, y0-dy/2, z0-dz/2; ...
    x0+dx/2, y0+dy/2, z0-dz/2;  x0-dx/2, y0+dy/2, z0-dz/2; ...
    x0-dx/2, y0-dy/2, z0+dz/2;  x0+dx/2, y0-dy/2, z0+dz/2; ...
    x0+dx/2, y0+dy/2, z0+dz/2;  x0-dx/2, y0+dy/2, z0+dz/2 ];

Palm_v   = cuboid(L_palm, W_palm, T_palm, 0, 0, 0);
JawL_v   = cuboid(T_jaw , W_jaw , H_jaw , -L_palm/2, 0, -H_jaw/2);
JawR_v   = cuboid(T_jaw , W_jaw , H_jaw ,  L_palm/2, 0, -H_jaw/2);

z_offset =  T_palm/2 + L_handle/2;               % handle sits on palm top
Handle_v = cuboid(T_handle, T_handle, L_handle, 0, 0, z_offset);

% Combine all vertices
V_local = [Palm_v; JawL_v; JawR_v; Handle_v];  % 32x3

%% ───── 3. Face definitions (6 faces per cuboid) ─────
cubeF = [1 2 3 4; 5 6 7 8; 1 2 6 5; 2 3 7 6; 3 4 8 7; 4 1 5 8];
Palm_f   = cubeF;
JawL_f   = cubeF + 8;
JawR_f   = cubeF + 16;
Handle_f = cubeF + 24;

F_local = [Palm_f; JawL_f; JawR_f; Handle_f];  % 24 faces

%% ───── 4. Optional alignment rotation (about y) ─────
theta = -pi/2;  % +90° about Y axis
Ry = [cos(theta) 0 sin(theta);
      0          1 0;
     -sin(theta) 0 cos(theta)];
T_align = eye(4);
T_align(1:3,1:3) = Ry;

%% ───── 5. Transform all vertices into world frame ─────
nV = size(V_local,1);
V_world_hom = g * T_align * [V_local.'; ones(1,nV)];
V_world = V_world_hom(1:3,:).';


                  % nV×3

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
    
    Xpatch(:,i) = x_here';
    Ypatch(:,i) = y_here';
    Zpatch(:,i) = z_here';

end

%% ───── 4. Optional alignment rotation (about y) ─────
theta = pi/2;  % +90° about Y axis
Ry = [cos(theta) 0 sin(theta);
      0          1 0;
     -sin(theta) 0 cos(theta)];
T_align = eye(4);
T_align(1:3,1:3) = Ry;

%% ───── 5. Transform all vertices into world frame ─────
nV = size(V_local,1);
V_world_hom = g * T_align * [V_local.'; ones(1,nV)];
V_world_2 = V_world_hom(1:3,:).';

end