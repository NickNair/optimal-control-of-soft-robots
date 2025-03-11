function positions = Copy_of_FK(q,prop)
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

 q_seg1 = q(1:2);
    q_seg2 = q(3:4);

% Strain Basis 
B = prop.B;

% Reference strain for the robot
xi_star  = prop.xi_star;

% Initialize material coordinate (X) range and number of segments
X = 0;  % Initial material coordinate
ns = floor(L / h);  % Number of segments

% Initialize positions matrix
[Xs, Ws, np] = Copy_of_GaussQuadrature(5,0.5);
ns=np;
% Stores the positions at intervals [0, h, 2h, ..., ns*h].
positions = zeros(4, 2*ns);

% Initial position at the origin
positions(:, 1) = [0; 0; 0; 1];

% Initial transformation matrix (identity matrix)
g = prop.g_X_init;



%% Forward Kinematics Calculation
% Loop over each segment to compute positions along the robot's axis
for i = 2:ns
    h = Xs(i) - Xs(i-1); % Interval length
    X = Xs(i-1);
    % Compute Magnus expansion
    [omega, omegad, Z_h] = Magnus(h, X , prop, q_seg1, q_seg1);

    % Compute exponential map and tangent map
    [g_h, T_h, Tdot_h] = exp_map_T_map_d(omega, omega);

    % Update configuration and twist
    g = g * g_h;

    % Calculate position relative to the origin
    positions(:, i) = g * positions(:, 1);
    X = X+h;

end
positions(:, ns + 1) = positions(:, ns);

for i = 2:ns
    h = Xs(i) - Xs(i-1); % Interval length
    X = Xs(i-1);
    % Compute Magnus expansion
    [omega, omegad, Z_h] = Magnus(h, X , prop, q_seg2, q_seg2);

    % Compute exponential map and tangent map
    [g_h, T_h, Tdot_h] = exp_map_T_map_d(omega, omega);

    % Update configuration and twist
    g = g * g_h;

    % Calculate position relative to the origin
    positions(:, ns + i) = g * positions(:, 1);
    X = X+h;

end

end