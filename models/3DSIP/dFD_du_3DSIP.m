function dFD_du = dFD_du_3DSIP(x, u ,prop)
% dFD_du: Computes the derivative of forward dynamics FD wrt to the input u
%

    % Number of degrees of freedom
    ndof = length(x) / 2;

    q = x(1:ndof);           % Extract generalized coordinates
    q_dot = x(ndof+1:end);   % Extract generalized velocities

    % Perform Gauss Quadrature to compute integration points and weights
    [Xs, Ws, np] = GaussQuadrature(10);

    % Initialize components of the dynamics equation
    M = zeros(ndof, ndof);   % Generalized mass matrix

    J = zeros(6, ndof);      % Strain Jacobian
    g = prop.g_X_init;       % Initial configuration

    % Loop through Gauss points for numerical integration
    for i = 2:np
         
        h = Xs(i) - Xs(i-1); % Interval length
        X = Xs(i-1);

        % Compute Magnus expansion
        [omega, omegad, Z_h] = Magnus(h, X, prop, q, q_dot);
        
        % Compute exponential map and tangent map
        [g_h, T_h, ~] = exp_map_T_map_d(omega, omegad);
        
        % Update strain Jacobians
        J = Adj(ginv(g_h)) * (J + T_h * Z_h);
           
        
        g = g * g_h;
        
        % Accumulate dynamics terms
        M = M + Ws(i) * J' * prop.M_bar * J; % Generalized mass
              
    end
    
    g(1:3,4) = zeros(3,1);
    fu_dyn = M \ J' * CoAdj(ginv(g)) *  [0 0 ; 1 0 ; 0 1; 0 0; 0 0; 0 0];
    
    % Output state derivative
    dFD_du = fu_dyn;
end
