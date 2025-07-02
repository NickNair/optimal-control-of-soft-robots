function dFD_du = dFD_du_SIP(x, u ,prop)
    ndof = length(x) / 2;

    q = x(1:ndof);           % Extract generalized coordinates
    q_dot = x(ndof+1:end);   % Extract generalized velocities

    % Perform Gauss Quadrature to compute integration points and weights
    [Xs, Ws, np] = GaussQuadrature(10);

    % Initialize components of the dynamics equation
    M = zeros(ndof, ndof);   % Generalized mass matrix
    C = zeros(ndof, ndof);   % Generalized Coriolis matrix
    G = zeros(ndof, 1);      % Generalized gravitational forces
    F = zeros(ndof, 1);      % Generalized gravitational forces

   
    J = zeros(6, ndof);      % Strain Jacobian
    Jd = zeros(6, ndof);     % Derivative of strain Jacobian
    eta = zeros(6, 1);       % Twist vector
    g = prop.g_X_init;       % Initial configuration
 
    q_joint = q(1);
    q_soft  = q(2:end);

    q_dot_joint = q_dot(1);
    q_dot_soft  = q_dot(2:end);
    
    xi_joint = prop.B_joint*q_joint + prop.xistar_joint;
    xid_joint = prop.B_joint*q_dot_joint;

    [g_h, T_h, Tdot_h] = exp_map_T_map_d(xi_joint,xid_joint);
    g = g * g_h;

    J = Adj(ginv(g_h)) * (J + [ T_h * prop.B_joint zeros(6,prop.ndof-1)]);
    Jd = Adj(ginv(g_h)) * (Jd + [ (adj_xi(eta) * T_h + Tdot_h) * prop.B_joint zeros(6,prop.ndof-1) ] ) ;
    
    eta = Adj(ginv(g_h)) * (eta + T_h * prop.B_joint * q_dot_joint);

    Jf = J;

    % Loop through Gauss points for numerical integration
    for i = 2:np
         
        h = Xs(i) - Xs(i-1); % Interval length
        X = Xs(i-1);

        % Compute Magnus expansion
        prop.B = prop.B_soft;
        prop.xi_star = prop.xi_star_soft;
        [omega, omegad, Z_h] = Magnus(h, X, prop, q_soft, q_dot_soft);
        
        % Compute exponential map and tangent map
        [g_h, T_h, Tdot_h] = exp_map_T_map_d(omega, omegad);

        
        
        % Update strain Jacobians
        J = Adj(ginv(g_h)) * (J + [ zeros(6,1) T_h * Z_h ]);

        % Update time derivative of the Jacobian
        B_Z1 = prop.B_soft(X + h * (1/2 - sqrt(3) / 6));
        B_Z2 = prop.B_soft(X + h * (1/2 + sqrt(3) / 6));
        Jd = Adj(ginv(g_h)) * (Jd + [ zeros(6,1) ( (adj_xi(eta) * T_h + Tdot_h) * Z_h+ T_h * ((sqrt(3) * h^2 / 6) * adj_xi(B_Z1 * q_dot_soft) * B_Z2)) ] );
        
        

        g = g * g_h;
        eta = Adj(ginv(g_h)) * (eta + T_h * omegad);

        % Accumulate dynamics terms
        M = M + Ws(i) * J' * prop.M_bar * J; % Generalized mass
         
        
    end
    g(1:3,4) = zeros(3,1);
    fu_dyn = M \ Jf' * CoAdj(ginv(g)) * [ 0; 1 ; 0 ; 0 ; 0 ; 0];
    
    % Output state derivative
    dFD_du = fu_dyn;
end
