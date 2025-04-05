function E = equilibriumSIP4dof(q, u, prop)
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



    q_seg1 = q(1:2);
    q_seg2 = q(3:4);
    

    % Perform Gauss Quadrature to compute integration points and weights
    [Xs, Ws, np] = Copy_of_GaussQuadrature(5,0.5);

    % Initialize components of the dynamics equation
   
    G = zeros(ndof, 1);      % Generalized gravitational forces

    J = zeros(6, ndof);      % Strain Jacobian
    
    g = prop.g_X_init;       % Initial configuration

    % Loop through Gauss points for numerical integration
    for i = 2:np
         
        h = Xs(i) - Xs(i-1); % Interval length
        X = Xs(i-1);

        % Compute Magnus expansion
        [omega, omegad, Z_h] = Magnus(h, X, prop, q_seg1, q_seg1);
        
        % Compute exponential map and tangent map
        [g_h, T_h, Tdot_h] = exp_map_T_map_d(omega, omegad);
        
        % Update strain Jacobians
        J = Adj(ginv(g_h)) * (J + [T_h * Z_h zeros(6,2)]);


        
        g = g * g_h;

        % Accumulate dynamics terms

        G = G + Ws(i) * J' * prop.M_bar * Adj(ginv(g)) * prop.G_bar; % Gravity

        
    end
    
    g(1:3,4) = zeros(3,1);
    F = J' * CoAdj(ginv(g)) *  [0; u(1) ; 0 ; 0 ; 0 ; 0];  % Gravity
    
    % Loop through Gauss points for numerical integration
    for i = 2:np
         
        h = Xs(i) - Xs(i-1); % Interval length
        X = Xs(i-1);

        % Compute Magnus expansion
        [omega, omegad, Z_h] = Magnus(h, X, prop, q_seg2, q_seg2);
        
        % Compute exponential map and tangent map
        [g_h, T_h, Tdot_h] = exp_map_T_map_d(omega, omegad);
        
        % Update strain Jacobians
        J = Adj(ginv(g_h)) * (J + [zeros(6,2) T_h * Z_h]);
       
        g = g * g_h;

        % Accumulate dynamics terms
        
        G = G + Ws(i) * J' * prop.M_bar * Adj(ginv(g)) * prop.G_bar; % Gravity

        
    end

    g(1:3,4) = zeros(3,1);
    F = F + J' * CoAdj(ginv(g)) *  [0; u(2) ; 0 ; 0 ; 0 ; 0];  % Gravity

     prop.K = blkdiag(prop.K,prop.K);
    prop.D = blkdiag(prop.D,prop.D);

E = prop.K*q - G - F;
end
