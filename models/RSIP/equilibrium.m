function E = equilibrium(q, prop)
% dynamics: Computes the state derivative of a soft robot
%
% Inputs:
%   x    - State vector [q; q_dot], where:
%          q      - Generalized coordinates (ndof x 1)
%          q_dot  - Generalized velocities (ndof x 1)
%   prop - Structure containing robot properties:
%          - g_X_init: Initial configuration (4x4 matrix, typically identity)
%          - B: Function handle for strain-displacement matrix
%          - xi_star: Reference strain vector
%          - M_bar: Screw inertia density matrix
%          - G_bar: Gravity wrench in the body frame
%          - K: Stiffness matrix
%          - D: Damping matrix
%
% Outputs:
%   x_dot - Time derivative of the state [q_dot; q_ddot] (2*ndof x 1)

    % Number of degrees of freedom
    ndof = length(q);

    % Perform Gauss Quadrature to compute integration points and weights
    [Xs, Ws, np] = GaussQuadrature(10);

    % Initialize components of the dynamics equation
    G = zeros(ndof, 1);      % Generalized gravitational forces

    J = zeros(6, ndof);      % Strain Jacobian
    g = prop.g_X_init;       % Initial configuration

    q_rigid = q(1:3);
    q_soft  = q(4:5);
    
    xi_rigid = prop.B_joint*q_rigid + prop.xistar_joint;

    [g_h, T_h, Tdot_h] = exp_map_T_map_d(xi_rigid,xi_rigid);
    g = g * g_h;

    J = Adj(ginv(g_h)) * (J + [ T_h * prop.B_joint zeros(6,2)]);
    


    % Loop through Gauss points for numerical integration
    for i = 2:np
         
        h = Xs(i) - Xs(i-1); % Interval length
        X = Xs(i-1);

        % Compute Magnus expansion
        [omega, omegad, Z_h] = Magnus(h, X, prop, q_soft, q_soft);
        
        % Compute exponential map and tangent map
        [g_h, T_h, Tdot_h] = exp_map_T_map_d(omega, omega);

        % Update strain Jacobians
        J = Adj(ginv(g_h)) * (J + [ zeros(6,3) T_h * Z_h ]);
        
        g = g * g_h;

        % Accumulate dynamics terms
        G = G + Ws(i) * J' * prop.M_bar * Adj(ginv(g)) * prop.G_bar; % Gravity

        
    end

E = prop.K*q - G;
end
