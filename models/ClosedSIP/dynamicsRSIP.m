function x_dot = dynamicsRSIP(x,u, prop)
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
 
    q_joint = q(1:2);
    q_soft  = q(3:4);
    q_joint2 = q(5:end);

    q_dot_joint = q_dot(1:2);
    q_dot_soft  = q_dot(3:4);
    q_dot_joint2  = q_dot(5:end);
    
    xi_joint = prop.B_joint*q_joint + prop.xistar_joint;
    xid_joint = prop.B_joint*q_dot_joint;

    [g_h, T_h, Tdot_h] = exp_map_T_map_d(xi_joint,xid_joint);
    g = g * g_h;

    J = Adj(ginv(g_h)) * (J + [ T_h * prop.B_joint zeros(6,prop.ndof-2)]);
    Jd = Adj(ginv(g_h)) * (Jd + [ (adj_xi(eta) * T_h + Tdot_h) * prop.B_joint zeros(6,prop.ndof-2) ] ) ;
    
    eta = Adj(ginv(g_h)) * (eta + T_h * prop.B_joint * q_dot_joint);

    Jf = J;
    gf=g;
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
        J = Adj(ginv(g_h)) * (J + [ zeros(6,2) T_h * Z_h  zeros(6,2)]);

        % Update time derivative of the Jacobian
        B_Z1 = prop.B_soft(X + h * (1/2 - sqrt(3) / 6));
        B_Z2 = prop.B_soft(X + h * (1/2 + sqrt(3) / 6));
        Jd = Adj(ginv(g_h)) * (Jd + [ zeros(6,2) ( (adj_xi(eta) * T_h + Tdot_h) * Z_h+ T_h * ((sqrt(3) * h^2 / 6) * adj_xi(B_Z1 * q_dot_soft) * B_Z2)) zeros(6,2) ] );
        
        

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
    gf(1:3,4) = zeros(3,1);
    F = Jf' * CoAdj(ginv(gf)) * [ 0; 0 ; 0 ; 0 ; 0 ; u(2)]; % Gravity
    gA = g; %tip 
    JA = J;
    JdA = Jd;

    g_end = prop.g_X_init;
    g_end(1,4) = 1;
    xi_joint = prop.B_joint2*q_joint2 + prop.xistar_joint;
    xid_joint = prop.B_joint2*q_dot_joint2;
    T_CL = eye(4);
    T_CL(1,1) = -1;
    T_CL(3,3) = -1;
    [g_h, T_h, Tdot_h] = exp_map_T_map_d(xi_joint,xid_joint);
    g = g_end * T_CL* g_h;

    J = Adj(ginv(g_h)) * ([ zeros(6,prop.ndof-2) T_h * prop.B_joint2 ]);
        eta = zeros(6, 1);       % Twist vector

    Jd = Adj(ginv(g_h)) * ([ zeros(6,prop.ndof-2) (adj_xi(eta) * T_h + Tdot_h) * prop.B_joint2  ] ) ;
    
    gf=g;
    Jf=J;
    gf(1:3,4) = zeros(3,1);
    F = F + Jf' * CoAdj(ginv(gf)) * [ 0; 0 ; 0 ; 0 ; 0 ; u(1)]; % Gravity
    % T_CL = eye(4);
    % T_CL(1,1) = -1;
    % T_CL(3,3) = -1;
    gB = g * T_CL;
    JB =  Adj(ginv(T_CL)) * J;  
    JdB =   Adj(ginv(T_CL)) * Jd;
   
    gBA = ginv(gB)*gA;
    OmegaBA = piecewise_logmap(gBA);%twist vector from B to A in R^6
    Adj_gBA = Adj(gBA);
    diffJAB = Adj_gBA*JA-JB; %in B frame

    diffJdAB = Adj_gBA*JdA-JdB; %in B frame
    Phi_p = [
    0 1 0 0 0 0;  % rotation about y
    0 0 0 1 0 0;  % x translation
    0 0 0 0 0 1   % z translation
]';

    A = Phi_p'*diffJAB;
    Ad= Phi_p'*(diffJdAB+adj_xi(diffJAB*q_dot)*Adj_gBA*JA);
    e = Phi_p'*OmegaBA;
    MA = [M, -A';A, zeros(3,3)];
    T_BS = 0.01;
    b = [-C * q_dot - prop.K * q - prop.D * q_dot + G + F ;-Ad*q_dot-(2/T_BS)*A*q_dot-(1/T_BS^2)*e];
    
    y =MA\b;

    % pos = g * [0;0;0;1];
    % Solve for accelerations
    % if sum(isnan(M))==0
    %     if rank(M)==ndof
    %         q_ddot =M \ (-C * q_dot - prop.K * q - prop.D * q_dot + G + F );
    %     else
    %         q_ddot =pinv(M) *(-C * q_dot - prop.K * q - prop.D * q_dot + G + F);
    %     end
    % else
    %     disp("NaN in Mass Matrix");
    %     q_ddot =[Inf;Inf];
    % 
    % end
    
    % Output state derivative
    
    x_dot = [q_dot; y(1:6)];
end
