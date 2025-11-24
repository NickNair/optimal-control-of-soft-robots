function x_dot = dynamicsSoftFuruta(x,u, prop)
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
    q_soft  = q(2:3);

    q_dot_joint = q_dot(1);
    q_dot_soft  = q_dot(2:3);
    
    xi_joint = prop.B_joint*q_joint + prop.xistar_joint;
    xid_joint = prop.B_joint*q_dot_joint;

    [g_h, T_h, Tdot_h] = exp_map_T_map_d(xi_joint,xid_joint);
    g = g * g_h;

    J = Adj(ginv(g_h)) * (J + [ T_h * prop.B_joint zeros(6,2)]);
    Jd = Adj(ginv(g_h)) * (Jd + [ (adj_xi(eta) * T_h + Tdot_h) * prop.B_joint zeros(6,2) ] ) ;
    
    eta = Adj(ginv(g_h)) * (eta + T_h * prop.B_joint * q_dot_joint);

    Jf = J;

    gi = [eye(3),[prop.Lrigid/2;0;0];[0 0 0 1]];
    gf = [eye(3),[prop.Lrigid/2;0;0];[0 0 0 1]];


    g  = g*gi;
    Ad_gi_inv = Adj(ginv(gi));
    J    = Ad_gi_inv*J;
    Jd   = Ad_gi_inv*Jd;
    eta  = Ad_gi_inv*eta;
    M = M + J' * prop.M_rlink * J; % Generalized mass
    C = C + J' * (adjCo(eta) * prop.M_rlink * J + prop.M_rlink * Jd); % Coriolis
    G = G + J' * prop.M_rlink * Adj(ginv(g)) * prop.G_bar; % Gravity
        
        % bringing all quantities to the end of rigid link
    g    = g*gf;

    % g_next = eye(4);
    % g_next(:,1) = [0; 0; 1; 0];
    % g_next(:,3) = [1; 0; 0; 0];
    % 
    % g    = g*g_next;

    Ad_gf_inv = Adj(ginv(gf));
    J    = Ad_gf_inv*J;
    Jd   = Ad_gf_inv*Jd;
    eta  = Ad_gf_inv*eta;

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
        C = C + Ws(i) * J' * (adjCo(eta) * prop.M_bar * J + prop.M_bar * Jd); % Coriolis
        G = G + Ws(i) * J' * prop.M_bar * Adj(ginv(g)) * prop.G_bar; % Gravity
        
        % if i==np
        %     F = F + J' * Adj(ginv(g)) * [ 0; 0 ; 0 ; 0 ; 0 ; 10]; % Gravity
        % end 
        
    end
    g(1:3,4) = zeros(3,1);
    F = Jf' * CoAdj(ginv(g)) * [ 0; 0 ; u ; 0 ; 0 ; 0]; % Gravity
        

    % pos = g * [0;0;0;1];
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
