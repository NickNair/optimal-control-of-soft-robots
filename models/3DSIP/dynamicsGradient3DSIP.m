function [dFD_dq,dFD_dqd,dFD_du]=dynamicsGradient3DSIP(q,qd,qdd,u,prop)

%% Initializing Variables
% Number of degrees of freedom
ndof = prop.ndof;

% Perform Gauss Quadrature to compute integration points and weights
[Xs, Ws, np] = GaussQuadrature(5);

% Initialize components of the dynamics equation
M = zeros(ndof, ndof);   % Generalized mass matrix


S   = zeros(6*np, ndof);      % Strain Jacobian
Sd  = zeros(6*np, ndof);      % Strain Jacobian
J    = zeros(6*np, ndof);      % Strain Jacobian
Jd   = zeros(6*np, ndof);     % Derivative of strain Jacobian
eta  = zeros(6*np, 1);       % Twist vector
etad = zeros(6*np, 1);       % Twist vector
g    = zeros(4*np,4);
Adg_hinv = zeros(6*np,6);

omega = zeros(6,np);        
Z = zeros(6*np,ndof);       %Joint basis. Z=Phi for rigid joints (sparse matrix, can we avoid?)
T = zeros(6*np,6);   
f = zeros(4,np);            %function of theta, required for the computations of Tangent operator
fd = zeros(4,np);           %required for the derivative of Tangent operator
adjOmegap = zeros(24*np,6);

R = zeros(6*np,ndof); 
Q = zeros(6*np,ndof);
Y = zeros(6*np,ndof);

R_B = zeros(6*np,ndof); 
L_B = zeros(6*np,ndof); 
Q_B = zeros(6*np,ndof);
Y_B = zeros(6*np,ndof);
g(1:4,:) = prop.g_X_init;       % Initial configuration
% g_here   = prop.g_X_init;
% eta_here  =  zeros(6, 1);
% etad_here = zeros(6, 1);
% J_here    =    zeros(6, ndof);
% Jd_here   =   zeros(6, ndof);
B_Z1_all = zeros(6*np,ndof);
B_Z2_all = zeros(6*np,ndof);

%% Forward Pass 

for i = 1:np-1
    h = Xs(i+1) - Xs(i); % Interval length
    X = Xs(i);
            
    B_Z1 = prop.B(X + h * (1/2 - sqrt(3) / 6));
    B_Z2 = prop.B(X + h * (1/2 + sqrt(3) / 6));
    B_Z1_all((i-1)*6+1:6*i,:)  = B_Z1;
    B_Z2_all((i-1)*6+1:6*i,:)  = B_Z2;

    [omega(:,i),Z((i-1)*6+1:6*i,:),g_h,T((i-1)*6+1:6*i,:),S_here,Sd_here,f(:,i),fd(:,i),adjOmegap((i-1)*24+1:24*i,:),dSdq_qd,dSdq_qdd,dSddq_qd]= ComputeForwardPassTerms(h,B_Z1,B_Z2,q,qd,qdd,prop.xi_star);
    
    g_here    =    g(4*(i-1)+1:4*(i),:);
    eta_here  =  eta(6*(i-1)+1:6*(i),:);
    etad_here = etad(6*(i-1)+1:6*(i),:);
    J_here    =    J(6*(i-1)+1:6*(i),:);
    Jd_here   =   Jd(6*(i-1)+1:6*(i),:);

    Adg_hinv_here = Adj( ginv( g_h ) );
    

    eta_p  =  eta_here + S_here * qd ;
    etad_p =  etad_here + S_here * qdd + adj_xi(eta_here)*S_here*qd + Sd_here*qd;
    
    
    R_here = adj_xi(eta_p)*S_here + dSdq_qd;
    
    L_here = adj_xi(etad_p)*S_here + adj_xi(eta_p)*R_here +adj_xi(eta_here)*dSdq_qd +dSddq_qd +dSdq_qdd;
    Q_here = L_here-adj_xi(Adj(ginv(g_here)) * prop.G_bar)*S_here;

    Y_here = R_here+Sd_here+adj_xi(eta_here)*S_here;

    g(4*(i)+1:4*(i+1),:)     = g_here*g_h;
    J(6*(i)+1:6*(i+1),:)     = Adg_hinv_here*(J_here + S_here);
    Jd(6*(i)+1:6*(i+1),:)    = Adg_hinv_here*(Jd_here + Sd_here + adj_xi(eta_here)*S_here);
    eta(6*(i)+1:6*(i+1),:)   = Adg_hinv_here*(eta_p);
    etad(6*(i)+1:6*(i+1),:)  = Adg_hinv_here*(etad_p);
    
    S(6*(i-1)+1:6*(i),:)     = S_here;
    Sd(6*(i-1)+1:6*(i),:)    = Sd_here;
    
    
    R(6*(i-1)+1:6*(i),:)    = R_here;
    Q(6*(i-1)+1:6*(i),:)    = Q_here;
    Y(6*(i-1)+1:6*(i),:)    = Y_here;
    R_B(6*(i)+1:6*(i+1),:)  = Adg_hinv_here*(R_B(6*(i-1)+1:6*(i),:)+R_here);
    L_B(6*(i)+1:6*(i+1),:)  = Adg_hinv_here*(L_B(6*(i-1)+1:6*(i),:)+L_here);
    Q_B(6*(i)+1:6*(i+1),:)  = Adg_hinv_here*(Q_B(6*(i-1)+1:6*(i),:)+Q_here);
    Y_B(6*(i)+1:6*(i+1),:)  = R_B(6*(i)+1:6*(i+1),:) + Jd(6*(i)+1:6*(i+1),:) ;
    
    Adg_hinv(6*(i-1)+1:6*(i),:)  = Adg_hinv_here;


    M = M + Ws(i+1) * J(6*(i)+1:6*(i+1),:)' * prop.M_bar * J(6*(i)+1:6*(i+1),:); % Generalized mass
end

g_tip        = g(4*(np-1)+1:4*(np),:); 
g_tip(1:3,4) = zeros(3,1);
J_tip        = J(6*(np-1)+1:6*(np),:);
F_local      = CoAdj(ginv(g_tip)) ;
% F_local = 0;

%% Backward Pass
ID       = zeros(ndof,1); %Generalized Inertial+Coriolis-External 
dID_dq   = zeros(ndof,ndof);
dID_dqd  = zeros(ndof,ndof);

M_C = zeros(6,6);
N_C = zeros(6,6);
F_C = zeros(6,1);
P_S = zeros(6,ndof);
U_S = zeros(6,ndof);
V_S = zeros(6,ndof);
W_S = zeros(6,ndof);

for i=np-1:-1:1
    h = Xs(i+1) - Xs(i); % Interval length
    X = Xs(i);
            
    B_Z1 = B_Z1_all((i-1)*6+1:6*i,:);
    B_Z2 = B_Z2_all((i-1)*6+1:6*i,:);

    coAdg_hinv_here = Adg_hinv(6*(i-1)+1:6*(i),:)'  ;
    Adg_hinv_here = coAdg_hinv_here'  ;

    g_here    = g(4*(i)+1:4*(i+1),:);
    eta_here  = eta(6*(i)+1:6*(i+1),:);
    etad_here = etad(6*(i)+1:6*(i+1),:);

    J_here    = J(6*(i-1)+1:6*(i),:);
    S_here    = S(6*(i-1)+1:6*(i),:);

    omega_here =  omega(:,i);
    Z_here     =  Z(6*(i-1)+1:6*(i),:);
    T_here     =  T(6*(i-1)+1:6*(i),:);
    f_here     =  f(:,i);
    fd_here    = fd(:,i) ;
    adjOmegap_here = adjOmegap((i-1)*24+1:24*(i),:);

    R_here = R(6*(i-1)+1:6*(i),:);
    Q_here = Q(6*(i-1)+1:6*(i),:);
    Y_here = Y(6*(i-1)+1:6*(i),:);

    R_B_here = R_B(6*(i-1)+1:6*(i),:);
    Q_B_here = Q_B(6*(i-1)+1:6*(i),:);
    Y_B_here = Y_B(6*(i-1)+1:6*(i),:);



    M_i = Ws(i+1) * prop.M_bar; 
    F_i= -M_i * Adj(ginv(g_here)) * prop.G_bar; % maybe add the force at the tip here 
    
    N_i = coadjbar(M_i*eta_here) + adjCo(eta_here)*M_i-M_i*adj_xi(eta_here);

    % F_i  = F_i+M_i*etad_here+adjCo(eta_here)*M_i*eta_here ;

    
    if i==np-1
        F_i  = F_i+M_i*etad_here+adjCo(eta_here)*M_i*eta_here - F_local*[ 0 ; u(1) ; u(2); 0 ; 0 ; 0];
    else
        F_i  = F_i+M_i*etad_here+adjCo(eta_here)*M_i*eta_here ;
    end
    

    M_C = coAdg_hinv_here*(M_i+M_C)*Adg_hinv_here;
    N_C = coAdg_hinv_here*(N_i+N_C)*Adg_hinv_here;
    F_C = coAdg_hinv_here*(F_i+F_C);
    
    %split to two steps to optimize computation
    P_S = coAdg_hinv_here*P_S;
    U_S = coAdg_hinv_here*U_S;
    V_S = coAdg_hinv_here*V_S;
    W_S = coAdg_hinv_here*W_S;

    P_S = P_S + coadjbar(F_C)*S_here;
    U_S = U_S + N_C*R_here + M_C * Q_here;
    V_S = V_S + N_C*S_here + M_C * Y_here;
    
    % B_Z1 = prop.B(X + h * (1/2 - sqrt(3) / 6));
    % B_Z2 = prop.B(X + h * (1/2 + sqrt(3) / 6));

    dSTdq_FC = compute_dSTdqFC(h,omega_here,B_Z1,B_Z2,Z_here,T_here,f_here,fd_here,adjOmegap_here,F_C);
                
    ID      =      ID + S_here'*F_C;
    dID_dq  =  dID_dq + dSTdq_FC + S_here'*(N_C*R_B_here+M_C*Q_B_here+U_S+P_S);
    dID_dqd = dID_dqd + S_here'*(N_C*J_here +M_C*Y_B_here+V_S);
    
end

dFD_dq  = M\(-prop.K-dID_dq);
dFD_dqd = M\(-prop.D-dID_dqd);
dFD_du = M \ (J_tip' * F_local * [0 0; 1 0 ; 0 1; 0  0; 0 0 ; 0 0]);

end
