function x_dot=nonCollocatedClosedLoop(x,u,prop)

 ndof = length(x) / 2;
    m    = 1;
    H    = [1 1/2 ; 1/2 1/3];
    Hinv  = [4 -6; -6 12];

    q = x(1:ndof);           % Extract generalized coordinates
    q_dot = x(ndof+1:end);   % Extract generalized velocities

    theta = Hinv * q;
    thetad = Hinv * q_dot;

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
        B_Z1 = prop.B(X + h * (1/2 - sqrt(3) / 6));
        B_Z2 = prop.B(X + h * (1/2 + sqrt(3) / 6));
        
        % Jd = Adj(ginv(g_h)) * (Jd + (adj_xi(eta) * T_h + Tdot_h) * Z_h+ T_h * ((sqrt(3) * h^2 / 6) * adj_xi(B_Z1 * q_dot) * B_Z2));
        % Jd = Adj(ginv(g_h)) * (Jd + Tdot_h*Z_h + adj_xi(eta) * (T_h * Z_h) );
        Jd = Adj(ginv(g_h)) * (Jd + (adj_xi(eta) * T_h + Tdot_h) * Z_h+ T_h * ( (sqrt(3) * h^2 / 6) * ( adj_xi(B_Z1 * thetad) * B_Z2 - adj_xi(B_Z2 * thetad) * B_Z1) ));


        g = g * g_h;
        eta = Adj(ginv(g_h)) * (eta + T_h * omegad);
        
        % Accumulate dynamics terms
        M = M + Ws(i) * J' * prop.M_bar * J; % Generalized mass
        C = C + Ws(i) * J' * (adjCo(eta) * prop.M_bar * J + prop.M_bar * Jd); % Coriolis
        G = G + Ws(i) * J' * prop.M_bar * Adj(ginv(g)) * prop.G_bar; % Gravity

        
    end

    M_tilde = Hinv * M * Hinv;
    C_tilde = Hinv * C * Hinv;
    G_tilde = Hinv * G ;
    K_tilde = Hinv * prop.K * Hinv;
    D_tilde = Hinv * prop.D * Hinv;

    h_pfl   = C_tilde * q_dot + K_tilde * q + D_tilde * q_dot - G_tilde;

    h1 = h_pfl(1);
    h2 = h_pfl(2);

    M11 = M_tilde(1,1);
    M22 = M_tilde(2,2);
    M21 = M_tilde(2,1);
    

    % u   = - [-0.2129   12.0758    1.1655    3.7675] * x ;
    
    tau = (h1 - (M11/M21)*h2 ) + (M21 - M11*M22/M21)*u;
    
    F   = [tau;0];
    
    % Solve for accelerations
    if sum(isnan(M))==0
        if rank(M)==ndof
            q_ddot =M_tilde \ ( -h_pfl + F );
        else
            q_ddot =pinv(M_tilde) \ ( -h_pfl + F );
        end
    else
        disp("NaN in Mass Matrix");
    end
    
    % Output state derivative
    
    x_dot = [q_dot; q_ddot];

end