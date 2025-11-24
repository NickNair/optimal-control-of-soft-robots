function [dID_dq,dID_dqd,dID_dqdd,dtau_dq,dtau_dqd,dtau_du]=TEST_dynamicsGradientRSIP(q,qd,qdd,u,prop)

%% Initializing Variables
% Number of degrees of freedom
ndof = prop.ndof;

% Perform Gauss Quadrature to compute integration points and weights
[Xs, Ws, np] = GaussQuadrature(10);

nj = np;
nc = np + 1;
ic = 1;
ij = 1;
% Initialize components of the dynamics equation
M = zeros(ndof, ndof);   % Generalized mass matrix

% Joint Variables 
omega = zeros(6,nj);        
Z = zeros(6*nj,ndof);      
gstep = zeros(4*nj,4);
Adg_hinv = zeros(6*nj,6);
T = zeros(6*nj,6);   

S   = zeros(6*nj, ndof);      
Sd  = zeros(6*nj, ndof);    
dSdq_qd = zeros(6*nj,ndof);  
dSdq_qdd = zeros(6*nj,ndof); 
dSddq_qd = zeros(6*nj,ndof); 

R = zeros(6*nj,ndof); 
L = zeros(6*nj,ndof); 
Q = zeros(6*nj,ndof);
Y = zeros(6*nj,ndof);

f = zeros(4,nj);            
fd = zeros(4,nj);           
adjOmegap = zeros(24*nj,6);

g    = zeros(4*nc,4);
J    = zeros(6*nc, ndof);     
Jd   = zeros(6*nc, ndof);     
eta  = zeros(6*nc, 1);       
etad = zeros(6*nc, 1);      

R_B = zeros(6*nc,ndof); 
L_B = zeros(6*nc,ndof); 
Q_B = zeros(6*nc,ndof);
Y_B = zeros(6*nc,ndof);

B_Z1_all = zeros(6*np,ndof-1);
B_Z2_all = zeros(6*np,ndof-1);


% Init
g(1:4,:) = prop.g_X_init;       

qr  = q(1);
qs  = q(2:end);

qrd  = qd(1);
qsd  = qd(2:end);

qrdd = qdd(1);
qsdd  = qdd(2:end);

% Rigid Joint 
g_here = g(1:4,:);
J_here = J(1:6,:);
Jd_here = Jd(1:6,:);
eta_here = eta(1:6,:);
etad_here = etad(1:6,:);

R_Bhere = R_B(1:6,:);
L_Bhere = L_B(1:6,:);
Q_Bhere = Q_B(1:6,:);
Y_Bhere = Y_B(1:6,:);

[omega(:,1),Z(1:6,1),g_h,T(1:6,:),S(1:6,1),Sd(1:6,1),f(:,1),fd(:,1),adjOmegap(1:24,:),dSdq_qd(1:6,1),dSdq_qdd(1:6,1),dSddq_qd(1:6,1)]= ComputeForwardPassTermsRigid(prop.B_joint,qr,qrd,qrdd,prop.xistar_joint);
Adg_hinv_here = Adj( ginv( g_h ) );

% fprintf('\n=== DEBUG: Outputs from ComputeForwardPassTermsRigid ===\n');
% qr
% qrd
% qrdd
% disp('omega(:,1):');      disp(omega(:,1));
% disp('Z(1:6,1):');        disp(Z(1:6,1));
% disp('g_h:');             disp(g_h);
% disp('T(1:6,:):');        disp(T(1:6,:));
% disp('S(1:6,1):');        disp(S(1:6,1));
% disp('Sd(1:6,1):');       disp(Sd(1:6,1));
% disp('f(:,1):');          disp(f(:,1));
% disp('fd(:,1):');         disp(fd(:,1));
% disp('adjOmegap(1:24,:):'); disp(adjOmegap(1:24,:));
% disp('dSdq_qd(1:6,1):');  disp(dSdq_qd(1:6,1));
% disp('dSdq_qdd(1:6,1):'); disp(dSdq_qdd(1:6,1));
% disp('dSddq_qd(1:6,1):'); disp(dSddq_qd(1:6,1));
% fprintf('=======================================================\n');

% Also print Adg_hinv_here for comparison
disp('Adg_hinv_here:'); disp(Adg_hinv_here);



eta_p  =  eta_here + S(1:6,1) * qrd ;
etad_p =  etad_here + S(1:6,1) * qrdd + adj_xi(eta_here)*S(1:6,1)*qrd + Sd(1:6,1)*qrd;

R(1:6,1)    = adj_xi(eta_p)*S(1:6,1) + dSdq_qd(1:6,1);
L(1:6,1)    = adj_xi(etad_p)*S(1:6,1) + adj_xi(eta_p)*R(1:6,1) ... 
             + adj_xi(eta_here)*dSdq_qd(1:6,1) +dSddq_qd(1:6,1) +dSdq_qdd(1:6,1);
Q(1:6,1)    = L(1:6,1) -adj_xi(Adj(ginv(g_here)) * prop.G_bar)*S(1:6,1);
Y(1:6,1)    = R(1:6,1) +Sd(1:6,1)+adj_xi(eta_here)*S(1:6,1);

g_here     = g_here*g_h;
J_here     = Adg_hinv_here*(J_here + S(1:6,:));
Jd_here    = Adg_hinv_here*(Jd_here + Sd(1:6,:) + adj_xi(eta_here)*S(1:6,:));
eta_here   = Adg_hinv_here*(eta_p);
etad_here  = Adg_hinv_here*(etad_p);

R_Bhere    = Adg_hinv_here*(R_Bhere+R(1:6,:));
L_Bhere    = Adg_hinv_here*(L_Bhere+L(1:6,:));
Q_Bhere    = Adg_hinv_here*(Q_Bhere+Q(1:6,:))
Y_Bhere    = R_Bhere + Jd_here ;
    
Adg_hinv(1:6,:)  = Adg_hinv_here;

ij = ij + 1;
ic = ic + 1;

%% Forward Pass 

for i = 1:np-1
    h = Xs(i+1) - Xs(i); % Interval length
    X = Xs(i);
            
    B_Z1 = prop.B_soft(X + h * (1/2 - sqrt(3) / 6));
    B_Z2 = prop.B_soft(X + h * (1/2 + sqrt(3) / 6));
    B_Z1_all((i-1)*6+1:6*i,:)  = B_Z1;
    B_Z2_all((i-1)*6+1:6*i,:)  = B_Z2;
    
    g(4*(ic-1)+1:4*(ic),:)  = g_here;
    J((ic-1)*6+1:6*ic,:)    = J_here;
    Jd((ic-1)*6+1:6*ic,:)   = Jd_here;
    eta((ic-1)*6+1:6*ic,:)  = eta_here;
    etad((ic-1)*6+1:6*ic,:) = etad_here;

    L_B((ic-1)*6+1:6*ic,:) = L_Bhere;
    R_B((ic-1)*6+1:6*ic,:) = R_Bhere;
    Q_B((ic-1)*6+1:6*ic,:) = Q_Bhere;
    Y_B((ic-1)*6+1:6*ic,:) = R_Bhere+Jd_here;
    
    ic = ic + 1;
    

    [omega(:,ij),Z((ij-1)*6+1:6*ij,2:end),g_h,T((ij-1)*6+1:6*ij,:),S((ij-1)*6+1:6*ij,2:end),Sd((ij-1)*6+1:6*ij,2:end),f(:,ij),fd(:,ij),adjOmegap((ij-1)*24+1:24*ij,:),dSdq_qd((ij-1)*6+1:6*ij,2:end),dSdq_qdd((ij-1)*6+1:6*ij,2:end),dSddq_qd((ij-1)*6+1:6*ij,2:end)]= ComputeForwardPassTerms(h,B_Z1,B_Z2,qs,qsd,qsdd,prop.xi_star_soft);
    Adg_hinv_here = Adj( ginv( g_h ) );

    

    eta_p  =  eta_here + S((ij-1)*6+1:6*ij,2:end) * qsd ;
    etad_p =  etad_here + S((ij-1)*6+1:6*ij,2:end) * qsdd + adj_xi(eta_here)*S((ij-1)*6+1:6*ij,2:end)*qsd + Sd((ij-1)*6+1:6*ij,2:end)*qsd;
    R((ij-1)*6+1:6*ij,2:end)    = adj_xi(eta_p)*S((ij-1)*6+1:6*ij,2:end) + dSdq_qd((ij-1)*6+1:6*ij,2:end);
    L((ij-1)*6+1:6*ij,2:end)    = adj_xi(etad_p)*S((ij-1)*6+1:6*ij,2:end) + adj_xi(eta_p)*R((ij-1)*6+1:6*ij,2:end) ... 
                 + adj_xi(eta_here)*dSdq_qd((ij-1)*6+1:6*ij,2:end) +dSddq_qd((ij-1)*6+1:6*ij,2:end) +dSdq_qdd((ij-1)*6+1:6*ij,2:end);
    Q((ij-1)*6+1:6*ij,2:end)    = L((ij-1)*6+1:6*ij,2:end) -adj_xi(Adj(ginv(g_here)) * prop.G_bar)*S((ij-1)*6+1:6*ij,2:end);
    Y((ij-1)*6+1:6*ij,2:end)    = R((ij-1)*6+1:6*ij,2:end) +Sd((ij-1)*6+1:6*ij,2:end)+adj_xi(eta_here)*S((ij-1)*6+1:6*ij,2:end);


    g_here     = g_here*g_h;
    J_here     = Adg_hinv_here*(J_here + S((ij-1)*6+1:6*ij,:));
    Jd_here    = Adg_hinv_here*(Jd_here + Sd((ij-1)*6+1:6*ij,:) + adj_xi(eta_here)*S((ij-1)*6+1:6*ij,:));
    eta_here   = Adg_hinv_here*(eta_p);
    etad_here  = Adg_hinv_here*(etad_p);
    
    R_Bhere    = Adg_hinv_here*(R_Bhere+R((ij-1)*6+1:6*ij,:));
    L_Bhere    = Adg_hinv_here*(L_Bhere+L((ij-1)*6+1:6*ij,:));
    Q_Bhere    = Adg_hinv_here*(Q_Bhere+Q((ij-1)*6+1:6*ij,:));
    Y_Bhere    = R_Bhere + Jd_here ;
        
    Adg_hinv((ij-1)*6+1:6*ij,:)  = Adg_hinv_here;
    
    ij = ij + 1;

    M = M + Ws(i+1) * J_here' * prop.M_bar * J_here; % Generalized mass
end


g(4*(ic-1)+1:4*(ic),:)  = g_here;
J((ic-1)*6+1:6*ic,:)    = J_here;
Jd((ic-1)*6+1:6*ic,:)   = Jd_here;
eta((ic-1)*6+1:6*ic,:)  = eta_here;
etad((ic-1)*6+1:6*ic,:) = etad_here;

L_B((ic-1)*6+1:6*ic,:) = L_Bhere;
R_B((ic-1)*6+1:6*ic,:) = R_Bhere;
Q_B((ic-1)*6+1:6*ic,:) = Q_Bhere;
Y_B((ic-1)*6+1:6*ic,:) = R_Bhere+Jd_here;

% g_tip        = g_here; 
% g_tip(1:3,4) = zeros(3,1);
% J_tip        = J_here;
% F_local      = CoAdj(ginv(g_tip)) ;
% F_local = 0;

%% Backward Pass
dID_dq   = zeros(ndof,ndof);
dID_dqd  = zeros(ndof,ndof);
dID_dqdd = zeros(ndof,ndof);
M_C = zeros(6,6);
N_C = zeros(6,6);
F_C = zeros(6,1);
P_S = zeros(6,ndof);
U_S = zeros(6,ndof);
V_S = zeros(6,ndof);
W_S = zeros(6,ndof);

ij = nj;
ic = nc;
ic=ic-1;
for i=np-1:-1:1
    h = Xs(i+1) - Xs(i); % Interval length
    X = Xs(i);

    coAdgstep = Adg_hinv((ij-1)*6+1:6*ij,:)';
    M_ap1 = Ws(i+1)*prop.M_bar;
    
    F_ap1 = -M_ap1*Adj(ginv(g(ic*4+1:4*(ic+1),:)))*prop.G_bar; %Gravity (external hence -ve)
                        % -Fk(i_sig*6+1:6*(i_sig+1)); %External point forces
    N_ap1 = coadjbar(M_ap1*eta(ic*6+1:6*(ic+1)))+adjCo(eta(ic*6+1:6*(ic+1)))*M_ap1-M_ap1*adj_xi(eta(ic*6+1:6*(ic+1)));
    F_ap1 = F_ap1+M_ap1*etad(ic*6+1:6*(ic+1))+adjCo(eta(ic*6+1:6*(ic+1)))*M_ap1*eta(ic*6+1:6*(ic+1));%inertial and Coriolis;
    M_C = coAdgstep*(M_ap1+M_C)*Adg_hinv((ij-1)*6+1:6*ij,:);
    N_C = coAdgstep*(N_ap1+N_C)*Adg_hinv((ij-1)*6+1:6*ij,:);
    F_C = coAdgstep*(F_ap1+F_C);

    %split to two steps to optimize computation
    P_S = coAdgstep*P_S;
    U_S = coAdgstep*U_S;
    V_S = coAdgstep*V_S;
    W_S = coAdgstep*W_S;

    P_S(:,2:end) = P_S(:,2:end)+coadjbar(F_C)*S((ij-1)*6+1:6*ij,2:end);
    U_S(:,2:end) = U_S(:,2:end)+N_C*R((ij-1)*6+1:6*ij,2:end)+M_C*Q((ij-1)*6+1:6*ij,2:end);
    V_S(:,2:end) = V_S(:,2:end)+N_C*S((ij-1)*6+1:6*ij,2:end)+M_C*Y((ij-1)*6+1:6*ij,2:end);
    W_S(:,2:end) = W_S(:,2:end)+M_C*S((ij-1)*6+1:6*ij,2:end);

            
    B_Z1 = B_Z1_all((i-1)*6+1:6*i,:);
    B_Z2 = B_Z2_all((i-1)*6+1:6*i,:);
    
    dSTdq_FC = compute_dSTdqFC(h,omega(:,ij),B_Z1,B_Z2,Z((ij-1)*6+1:6*ij,2:end),T((ij-1)*6+1:6*ij,:),f(:,ij),fd(:,ij),adjOmegap((ij-1)*24+1:24*ij,:),F_C);
    dSTdq_FC_full = zeros(ndof-1,ndof);
    dSTdq_FC_full(:,2:end) = dSTdq_FC;
    dID_dq(2:end,:) = dID_dq(2:end,:)+dSTdq_FC_full+S((ij-1)*6+1:6*ij,2:end)'*(N_C*R_B((ic-1)*6+1:6*ic,:)+M_C*Q_B((ic-1)*6+1:6*ic,:)+U_S+P_S);
%     fprintf('\n=== DEBUG: Updating dID_dq(2:end,:) ===\n');
% disp('dSTdq_FC_full:'); 
% disp(dSTdq_FC_full);
% 
% disp('S((ij-1)*6+1:6*ij, 2:end):');
% disp(S((ij-1)*6+1:6*ij, 2:end));
% 
% disp('N_C:'); 
% disp(N_C);
% 
% disp('R_B((ic-1)*6+1:6*ic, :):');
% disp(R_B((ic-1)*6+1:6*ic, :));
% 
% disp('M_C:'); 
% disp(M_C);
% 
% disp('Q_B((ic-1)*6+1:6*ic, :):');
% disp(Q_B((ic-1)*6+1:6*ic, :));
% 
% disp('U_S:'); 
% disp(U_S);
% 
% disp('P_S:'); 
% disp(P_S);
% 
% fprintf('=================================================\n');
    dID_dqd(2:end,:) = dID_dqd(2:end,:)+S((ij-1)*6+1:6*ij,2:end)'*(N_C*J((ic-1)*6+1:6*ic,:)+M_C*Y_B((ic-1)*6+1:6*ic,:)+V_S);
    dID_dqdd(2:end,:) = dID_dqdd(2:end,:)+S((ij-1)*6+1:6*ij,2:end)'*(M_C*J((ic-1)*6+1:6*ic,:)+W_S);

    ic = ic-1;
    ij = ij-1  ;
end

coAdgstep = Adg_hinv((ij-1)*6+1:6*ij,:)';
 
M_C = coAdgstep*(M_ap1+M_C)*Adg_hinv((ij-1)*6+1:6*ij,:);
N_C = coAdgstep*(N_ap1+N_C)*Adg_hinv((ij-1)*6+1:6*ij,:);
F_C = coAdgstep*(F_ap1+F_C);
% 
%split to two steps to optimize computation
P_S = coAdgstep*P_S;
U_S = coAdgstep*U_S;
V_S = coAdgstep*V_S;
W_S = coAdgstep*W_S;

% 
P_S(:,1) = P_S(:,1)+coadjbar(F_C)*S((ij-1)*6+1:6*ij,1);
U_S(:,1) = U_S(:,1)+N_C*R((ij-1)*6+1:6*ij,1)+M_C*Q((ij-1)*6+1:6*ij,1);
V_S(:,1) = V_S(:,1)+N_C*S((ij-1)*6+1:6*ij,1)+M_C*Y((ij-1)*6+1:6*ij,1);
W_S(:,1) = W_S(:,1)+M_C*S((ij-1)*6+1:6*ij,1);

%
% omega(:,ij),Z((ij-1)*6+1:6*ij,1)
% f(:,ij)
% fd(:,ij)
% adjOmegap((ij-1)*24+1:24*ij,:)
dSTdq_FC = compute_dSTdqFCRigid(h,omega(:,ij),Z((ij-1)*6+1:6*ij,1),f(:,ij),fd(:,ij),adjOmegap((ij-1)*24+1:24*ij,:),F_C);
dSTdq_FC_full = zeros(1,ndof);
dSTdq_FC_full(:,1) = dSTdq_FC;
dID_dq(1,:) = dID_dq(1,:)+dSTdq_FC_full+S((ij-1)*6+1:6*ij,1)'*(N_C*R_B((ic-1)*6+1:6*ic,:)+M_C*Q_B((ic-1)*6+1:6*ic,:)+U_S+P_S);
dID_dqd(1,:) = dID_dqd(1,:)+S((ij-1)*6+1:6*ij,1)'*(N_C*J((ic-1)*6+1:6*ic,:)+M_C*Y_B((ic-1)*6+1:6*ic,:)+V_S);
dID_dqdd(1,:) = dID_dqdd(1,:)+S((ij-1)*6+1:6*ij,1)'*(M_C*J((ic-1)*6+1:6*ic,:)+W_S);
% dID_dq
% dID_dqd
dtau_dq = -prop.K;
dtau_dqd = -prop.D;
dtau_du= [1; zeros(prop.ndof-1,1)];
B = dtau_du;
M = dID_dqdd;
dFDdq  = M\(dtau_dq-dID_dq);
dFDdqd = M\(dtau_dqd-dID_dqd);

%% Gradients
fx_continous = [zeros(prop.ndof, prop.ndof), eye(prop.ndof); dFDdq, dFDdqd];
fu_continous = [zeros(prop.ndof, 1); M\B];

fx = eye(2*prop.ndof) + fx_continous*prop.dt;
fu = fu_continous*prop.dt;
end
