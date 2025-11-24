function x_dot = dynamicsSIP(x, u ,prop)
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
    ndof = length(x) / 2;

    q = x(1:ndof);           % Extract generalized coordinates
    q_dot = x(ndof+1:end);   % Extract generalized velocities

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
         
        h = (Xs(i) - Xs(i-1))*prop.L; % Interval length
        X = Xs(i-1);

        % Compute Magnus expansion
        [omega, omegad, Z_h] = Magnus(h, X, prop, q, q_dot);
        
        % Compute exponential map and tangent map
        [g_h, T_h, Tdot_h] = exp_map_T_map_d(omega, omegad);
   
        % Update strain Jacobians
        J = Adj(ginv(g_h)) * (J + T_h * Z_h);
        
        % Update time derivative of the Jacobian
        B_Z1 = prop.B(X + (h/prop.L) * (1/2 - sqrt(3) / 6));
        B_Z2 = prop.B(X + (h/prop.L) * (1/2 + sqrt(3) / 6));
        
        % Jd = Adj(ginv(g_h)) * (Jd + (adj_xi(eta) * T_h + Tdot_h) * Z_h+ T_h * ((sqrt(3) * h^2 / 6) * adj_xi(B_Z1 * q_dot) * B_Z2));
        % Jd = Adj(ginv(g_h)) * (Jd + Tdot_h*Z_h + adj_xi(eta) * (T_h * Z_h) );
        Jd = Adj(ginv(g_h)) * (Jd + (adj_xi(eta) * T_h + Tdot_h) * Z_h+ T_h * ( (sqrt(3) * h^2 / 6) * ( adj_xi(B_Z1 * q_dot) * B_Z2 - adj_xi(B_Z2 * q_dot) * B_Z1) ));


        g = g * g_h;
        eta = Adj(ginv(g_h)) * (eta + T_h * omegad);
        
        % Accumulate dynamics terms
        
        M = M + Ws(i) * J' * prop.M_bar * J; % Generalized mass
        C = C + Ws(i) * J' * (adjCo(eta) * prop.M_bar * J + prop.M_bar * Jd); % Coriolis
        G = G + Ws(i) * J' * prop.M_bar * Adj(ginv(g)) * prop.G_bar; % Gravity

        if i==5
            J_dist = J;
            g_dist = g;
        end
    end
    
    g(1:3,4) = zeros(3,1);
    F = J' * CoAdj(ginv(g)) *  [0; u ; 0 ; 0 ; 0 ; 0]  ;  % Gravity    
    
    % Solve for accelerations
    if sum(isnan(M))==0
        if rank(M)==ndof
            q_ddot =M \ (-C * q_dot - prop.K * q - prop.D * q_dot + G + F );
        else
            q_ddot =pinv(M) *(-C * q_dot - prop.K * q - prop.D * q_dot + G + F);
        end
    else
        disp("NaN in Mass Matrix");
        q_ddot =[Inf;Inf];

    end
    
    % Output state derivative
    
    x_dot = [q_dot; q_ddot];
end
