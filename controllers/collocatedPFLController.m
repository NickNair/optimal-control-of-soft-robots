function [tau]=collocatedPFLController(x,prop)

    ndof = length(x) / 2;
    H    = [1 1/2 ; 1/2 1/3];
    Hinv  = [4 -6; -6 12];

    theta = x(1:ndof);           % Extract generalized coordinates
    thetad = x(ndof+1:end);   % Extract generalized velocities

    q = H * theta;
    q_dot = H* thetad;

    % Perform Gauss Quadrature to compute integration points and weights
    [Xs, Ws, np] = GaussQuadrature(prop.np);

    % Initialize components
    M = zeros(ndof, ndof);   % Mass
    C = zeros(ndof, ndof);   % Coriolis
    G = zeros(ndof, 1);      % Gravity
    J = zeros(6, ndof);
    Jd = zeros(6, ndof);
    eta = zeros(6, 1);
    g = prop.g_X_init;

    % Loop through Gauss points
    for i = 2:np
        h = Xs(i) - Xs(i-1);
        X = Xs(i-1);

        [omega, omegad, Z_h] = Magnus(h, X, prop, theta, thetad);
        [g_h, T_h, Tdot_h] = exp_map_T_map_d(omega, omegad);
        
        J = Adj(ginv(g_h)) * (J + T_h * Z_h);

        B_Z1 = prop.B(X + h * (1/2 - sqrt(3) / 6));
        B_Z2 = prop.B(X + h * (1/2 + sqrt(3) / 6));
        
        Jd = Adj(ginv(g_h)) * (Jd + (adj_xi(eta) * T_h + Tdot_h) * Z_h ...
              + T_h * ( (sqrt(3) * h^2 / 6) * ( adj_xi(B_Z1 * thetad) * B_Z2 - adj_xi(B_Z2 * thetad) * B_Z1) ));
        
        g = g * g_h;
        eta = Adj(ginv(g_h)) * (eta + T_h * omegad);
        
        M = M + Ws(i) * J' * prop.M_bar * J;
        C = C + Ws(i) * J' * (adjCo(eta) * prop.M_bar * J + prop.M_bar * Jd);
        G = G + Ws(i) * J' * prop.M_bar * Adj(ginv(g)) * prop.G_bar;
    end

    % Transform matrices
    M_tilde = Hinv * M * Hinv;
    C_tilde = Hinv * C * Hinv;
    G_tilde = Hinv * G ;
    K_tilde = Hinv * prop.K * Hinv;
    D_tilde = Hinv * prop.D * Hinv;

    % Calculate dynamics
    h_pfl = C_tilde * q_dot + K_tilde * q + D_tilde * q_dot - G_tilde;

    h1 = h_pfl(1);
    h2 = h_pfl(2);

    M11 = M_tilde(1,1);
    M22 = M_tilde(2,2);
    M21 = M_tilde(2,1);

    % Your feedback control
    u = -5.44* q(1) - 3.27 * q_dot(1);
    % u    = -prop.K_gain * [q;q_dot];
    
    % Output only the control torque
    tau = (h1 - (M21/M22)*h2 ) + (M11 - M21^2/M22)*u;
    
end
