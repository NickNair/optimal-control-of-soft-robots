function [u] = ESC(x,prop)

    ndof = length(x) / 2;
    H    = [1 1/2 ; 1/2 1/3];
    Hinv  = [4 -6; -6 12];

    theta = x(1:ndof);           % Extract generalized coordinates
    thetad = x(ndof+1:end);   % Extract generalized velocities
    
    
    q = H * theta;
    q_dot = H * thetad;

    q(2) = 0;
    q_dot(2) = 0;

    theta = Hinv * q;
    thetad  = Hinv * q_dot;



    % Perform Gauss Quadrature to compute integration points and weights
    [Xs, Ws, np] = GaussQuadrature(prop.np);

    % Initialize components of the dynamics equation
    M = zeros(ndof, ndof);   % Generalized mass matrix
    C = zeros(ndof, ndof);   % Generalized Coriolis matrix
    G = zeros(ndof, 1);      % Generalized gravitational forces

    J = zeros(6, ndof);      % Strain Jacobian
    Jd = zeros(6, ndof);     % Derivative of strain Jacobian
    eta = zeros(6, 1);       % Twist vector
    g = prop.g_X_init;       % Initial configuration

    % Loop through Gauss points for numerical integration
    for i = 2:np
         
        h = Xs(i) - Xs(i-1); % Interval length
        X = Xs(i-1);

        % Compute Magnus expansion
        [omega, omegad, Z_h] = Magnus(h, X, prop, theta, thetad);
        
        % Compute exponential map and tangent map
        [g_h, T_h, Tdot_h] = exp_map_T_map_d(omega, omegad);
        
        % Update strain Jacobians
        J = Adj(ginv(g_h)) * (J + T_h * Z_h);
        
        % Update time derivative of the Jacobian
        % B_Z1 = prop.B(X + h * (1/2 - sqrt(3) / 6));
        % B_Z2 = prop.B(X + h * (1/2 + sqrt(3) / 6));
        
        % Jd = Adj(ginv(g_h)) * (Jd + (adj_xi(eta) * T_h + Tdot_h) * Z_h+ T_h * ((sqrt(3) * h^2 / 6) * adj_xi(B_Z1 * q_dot) * B_Z2));
        % Jd = Adj(ginv(g_h)) * (Jd + Tdot_h*Z_h + adj_xi(eta) * (T_h * Z_h) );
        % Jd = Adj(ginv(g_h)) * (Jd + (adj_xi(eta) * T_h + Tdot_h) * Z_h+ T_h * ( (sqrt(3) * h^2 / 6) * ( adj_xi(B_Z1 * thetad) * B_Z2 - adj_xi(B_Z2 * thetad) * B_Z1) ));


        g = g * g_h;
        eta = Adj(ginv(g_h)) * (eta + T_h * omegad);
        
        % Accumulate dynamics terms
        G = G + Ws(i) * J' * prop.M_bar * Adj(ginv(g)) * prop.G_bar; % Gravity

        
    end

    G_tilde = Hinv * G ;
    K_tilde = Hinv * prop.K * Hinv;

    V_tot_dq = -G_tilde + K_tilde * q;

    u =  V_tot_dq(1)  - 15 * q(1) - 0.005 * q_dot(1);
    

end

