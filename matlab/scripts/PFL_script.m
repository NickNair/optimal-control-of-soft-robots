%--------------------------------------------------------------------------
% Title       : Swing-Up Control of SIP using iLQR version 3
% Author      : Nikhil Nair
% Created on  : 25th Mar 2025
% Last Edited : 
% Description :
%   - SIP using GVS
%   - iLQR algorithm
%   - uses improved line search and regularization
%   - uses analytical gradients 
%--------------------------------------------------------------------------
 

clear;
clc;
close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('SIP');


Example = 1; % choose example number (1/2) ref. Thesis Journal
subcase = 2;
%% Properties for 2D GVS Model

prop.analytical = 1; % 0 for numerical and 1 for analytical derivatives

% Load properties of 2D SIP model
prop.L = 0;  % Total length of the soft robot
prop.B = @(X) [0 0 ; 1 X ; zeros(4, 2)];  % Basis function for curvature modeling
prop.ndof = 2;
prop.np = 10;
prop.h = 0.01;  % Spatial discretization step size
prop.xi_star = [0; 0; 0; 1; 0; 0];  % Reference strain (desired strain)
prop.g_X_init = eye(4);  % Initial transformation matrix (identity matrix)
prop.g_X_init(:,1) = [0 ; 0 ; 1 ; 0 ];
prop.g_X_init(:,3) = [-1 ; 0 ; 0  ; 0];
prop.dist = 0;

% Material properties
% Young's modulus (elasticity)
q_eq_0 = [8;-6];

if Example == 1
    prop.E = 1e6;
elseif Example==2
    prop.E = 1e6;
elseif Example==3
    prop.E = 1e6;
    if subcase==1
        prop.ndof = 2;
        prop.B = @(X) [0 0 ; 1 X ; zeros(4, 2)];  % Basis function for curvature modeling
    elseif subcase==2
        prop.ndof = 3;
        prop.B = @(X) [zeros(1,3); 1 X X^2; zeros(4, 3)];  % Basis function for curvature modeling
        q_eq_0 = [8;-6;0];
    elseif subcase==3
        prop.ndof = 4;
        prop.B = @(X) [zeros(1,4); 1 X X^2 X^3 ; zeros(4, 4)];  % Basis function for curvature modeling
        q_eq_0 = [8;-6;zeros(2,1)];
    end
    
end
  
prop.v = 0.5;  % Poisson's ratio
prop.G = prop.E/(2*(1+prop.v));  % Shear modulus (rigidity)
prop.r = 0.03;
Jy = (pi/4)*prop.r^4;
Jz = Jy;
Jx = Jy + Jz;
A  = pi*prop.r^2;
prop.M_bar = 1e3 * diag([Jx, Jy,Jz, A, A ,A]);  % Screw inertia density matrix
prop.Sigma = diag([prop.G*Jx, prop.E*Jy, prop.E*Jz, A*prop.E, A*prop.G, A*prop.G]);
prop.Upsilon = 1e4 * diag([Jx, 3*Jy, 3*Jz, 3*A, A, A]);
prop.K = computeK(prop);  % Stiffness matrix
prop.D = computeD(prop);  % Damping matrix
prop.G_bar = [0; 0; 0; 0; 0; -9.81]; 

figure;
E = @(q, prop) equilibrium_nonzero_tau(q, 2, prop);  % Equilibrium function
q_eq = fsolve(@(q) equilibrium(q, prop), q_eq_0);  % Solve for equilibrium
q_eq2 = fsolve(@(q) equilibrium_nonzero_tau(q, -13, prop), 10*rand(2,1));  % Solve for equilibrium
q_eq3 = fsolve(@(q) equilibrium_nonzero_tau(q, 19, prop), 1*rand(2,1));  % Solve for equilibrium

[points,~,~,~,~] = FK(q_eq ,prop);
% Plot the robot's configuration in 3D space
plot(points(1, :),points(3, :), 'LineWidth', 4);
axis equal;
% legend(["Nikhil Sim","SoroSim"]);
grid on;

ylim([-1 1]);
xlim([-1 1]);

prop.qeq =  q_eq;

%%

H    = [1 1/2 ; 1/2 1/3];
Hinv  = [4 -6; -6 12];


prop.xinit =  [ H zeros(2,2); zeros(2,2) H ] * [ prop.qeq ;zeros(prop.ndof,1)];

prop.qinit =  prop.qeq;

prop.dt = 0.01;
prop.Nx = prop.ndof * 2;
prop.Nu = 1;

% trajectory parameters 

if Example==1
    N  = 500;
elseif Example==2
    N  = 100;
elseif Example==3
    N   =  1000;
    prop.dt = 0.005;
end

ndof = prop.ndof;
f   = noncollocatedPFL([0;0;0;0] ,0,prop);
FD  = f(ndof+1:end);
eps = 1e-4;

dFD_dq  = zeros(ndof,ndof);
dFD_dqd = zeros(ndof,ndof);

for i=1:ndof
    dir = zeros(2*ndof,1);
    dir(i) = 1 ;
    f = noncollocatedPFL([0;0;0;0] + eps*dir,0,prop) ;
    FD_eps  = f(ndof+1:end);
    dFD_dq(:,i) = (FD_eps- FD)/eps;
    dir = zeros(2*ndof,1);
    dir(ndof+ i) = 1 ;
    f = noncollocatedPFL([0;0;0;0] + eps*dir,0,prop) ;
    FD_eps  = f(ndof+1:end);
    dFD_dqd(:,i) = (FD_eps- FD)/eps;

    f = noncollocatedPFL([0;0;0;0],eps,prop) ;
    FD_eps  = f(ndof+1:end);
    dFD_du = (FD_eps- FD)/eps;
end

A_lin = [ 0 0 1 0; 
          0 0 0 1; 
          dFD_dq dFD_dqd];
B_lin  = [0;0;dFD_du];

[K_gain,~,~] = lqr(A_lin,B_lin,1e-4*eye(4),1e-3);
%%

tspan =0:0.01:5;%;  % Time span for simulation
[t, y] = ode45(@(t, x) noncollocatedPFL(x,-K_gain*x,prop), [0 10] , prop.xinit);

y_ = zeros(size(y,1),4);

for i=1:size(y,1)
    y_(i,:) = ([ Hinv zeros(2,2); zeros(2,2) Hinv ]  * y(i,:)')';
end


figure;
stairs(t, y_(1:end,1), 'b', 'LineWidth', 4); % Blue line, thicker
hold on;
stairs(t, y_(1:end,2), 'g', 'LineWidth', 4); % Green line, thicker
hold on;


%%
% clc
% close all
% 
% X_sim = zeros(N+1,Nx);
% U_sim = zeros(N,Nu);
% 
% X_sim(1,:) = prop.xinit ; 
% for i=1:N
% 
%     X_sim(i+1,:) = X_sim(i+1,:) +  (collocated(X_sim(i,:)',prop))' ;
%     ddp.U0 = [ ddp.U0(2:end); 0 ];
% 
% end
%%
% k = prop.dt*(1:5*ddp.N);
% 
% figure;
% 
% % Right subplot: U_sim plot
% subplot(1,2,2);
% 
% stairs(k, U_sim, 'LineWidth', 4); % Thicker line
% hold on;
% % stairs(k, U, 'k--','LineWidth', 2); % Thicker line
% % hold on;
% 
% hold off;
% 
% xlabel('$t \ (s)$',Interpreter='latex');
% ylabel('$u(t)$',Interpreter='latex');
% title('Control Input Over Time');
% grid on;
% leg1 = legend('$u$', '$u_{ref}$');
% set(leg1,'Interpreter','latex');
% set(gca,'fontsize',25)
% 
% 
% % Left subplot: X_sim and X plots
% subplot(1,2,1);
% stairs(k, X_sim(1:end-1,1), 'b', 'LineWidth', 4); % Blue line, thicker
% hold on;
% % stairs(k, X(1:end-1,1), 'k--', 'LineWidth', 2); % Red dashed line
% hold on;
% stairs(k, X_sim(1:end-1,2), 'g', 'LineWidth', 4); % Green line, thicker
% hold on;
% % stairs(k, X(1:end-1,2), 'k--', 'LineWidth', 2); % Black dashed line
% hold on;
% % x = [6   6.5  6.5 6];
% % y = [-20 -20 10 10];
% % patch(x,y,'red','FaceAlpha',.3);
% hold off;
% 
% set(gca,'fontsize',25)
% 
% 
% xlabel('$t \ (s)$',Interpreter='latex');
% ylabel('$q_0(t),q_1(t)$',Interpreter='latex');
% title('State Evolution');
% leg1 = legend('$q_{1}$', '$q_{ref,1}$', '$q_{2}$', '$q_{ref,2}$');
% grid on;
% set(leg1,'Interpreter','latex');
% figure;
% plot(ddp.total_costs,'b','LineWidth',2);
% grid on;
% xlabel('iteration(k)');
% ylabel('Total Cost');
% title('State Evolution');


%%
prop.title = "SIP iLQR E="+ prop.E+"Pa";
prop.video_filename = "iLQR_"+ prop.E+"Pa";
plot_robot(y_,prop);



%% Functions 
function cost=J(X,U,ddp)

% cost = 0;
% xg = ddp.x_goal;
% for i=1:size(U)
%     W = ddp.W{i};
%     R = ddp.R{i};
% 
%     dx = X(i,:)' - xg;
%     u = U(i);
%     cost = cost + (0.5 * dx' * W * dx + 0.5 * u * R * u);  
% end
% dx = X(end,:)' - xg;
% W = ddp.W{size(U)+1};
% cost = cost + 0.5 * dx' * W * dx;

cost = 0;
xg = ddp.x_goal;
for i=1:size(U)
    W = ddp.W{i};
    R = ddp.R{i};
    
    dx = X(i,:)' - ddp.x_goal(i,:)';

    u = U(i);
    cost = cost + (0.5 * dx' * W * dx + 0.5 * u * R * u);  
end
dx = X(end,:)' - ddp.x_goal(end,:)';
W = ddp.W{size(U)+1};
cost = cost + 0.5 * dx' * W * dx;
end



function x_next = fd(x,u,prop)

dt = prop.dt;
x_next = x + dt*dynamicsSIP(x,u,prop);

end


% TODO : Can be optimized with vectrized implementation
function [fx,fu]=derivatives(x,u,prop)

dt = prop.dt;
ndof = prop.ndof;
q =  x(1:ndof);         
qd = x(ndof+1:end);   
if prop.analytical==0
    % disp("Numerical")
    prop.np = 10;
    [dFD_dq,dFD_dqd]=dynamicsGradientSIPNum(x,u,prop);
    dFD_du = dFD_du_SIP(x,u,prop);
else
    % disp("Analytical:")
    prop.np = 5;
    xd = dynamicsSIP(x,u,prop);
    qdd= xd(ndof+1:end);
    [dFD_dq,dFD_dqd,dFD_du]=dynamicsGradientSIP(q,qd,qdd,u,prop);
end

fx = eye(ndof*2) + dt*[ zeros(ndof,ndof) eye(ndof); 
                    dFD_dq           dFD_dqd   ];

% fu = dfd_du = dt * df_du = [ 0 ; dFD_du ]; FD = M^(-1) ( ..... )
fu = [  zeros(prop.ndof,1); 
        dt*dFD_du];

end





















