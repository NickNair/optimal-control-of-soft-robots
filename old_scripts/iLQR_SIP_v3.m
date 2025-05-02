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
addpath("utils/gvs");
addpath("controllers/");
addpath("models/SIP");

Example = 3; % choose example number (1/2) ref. Thesis Journal
subcase = 1;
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
% q_eq_0 = [pi/4;-pi/4];

if Example == 1
    prop.E = 4e6;
elseif Example==2
    prop.E = 1e6;
elseif Example==3
    prop.E = 1e5;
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
q_eq2 = fsolve(@(q) equilibrium_nonzero_tau(q, -1, prop), 1*rand(2,1));  % Solve for equilibrium
q_eq3 = fsolve(@(q) equilibrium_nonzero_tau(q, 0.02, prop), 1*rand(2,1));  % Solve for equilibrium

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


prop.xinit = [ prop.qeq ;zeros(prop.ndof,1)];

prop.qinit =  prop.qeq;

prop.dt = 0.01;
ddp.Nx = prop.ndof * 2;
ddp.Nu = 1;

% trajectory parameters 

if Example==1
    ddp.N  = 500;
elseif Example==2
    ddp.N  = 500;
elseif Example==3
    
    prop.dt = 1e-4;
    ddp.N   = round(3/prop.dt);
end


Nx = ddp.Nx;
Nu = ddp.Nu;
N  = ddp.N;

if Example==1
    %  works for 4e6 stiffness N = 500
    for i=1:ddp.N+1
        if(i <= 500)
           ddp.W{i}= 0.1*eye(4);
        else 
           ddp.W{i}= 1e-7*diag([1e7, 1e7 ,1e6 ,1e6]);
        end
        ddp.R{i} = 1;
    end
  
elseif Example==2
    
    % best for initial conditions close to the upwards equilibrium
    % for i=1:ddp.N+1
    %     if(i <=500)
    %        ddp.W{i}= 1e3*blkdiag(10,10,1,1);
    %     else
    %          % ddp.W{i}= 1e-2*blkdiag(15,5,1,1);
    %          ddp.W{i}= 1e6*blkdiag(10,10,1,1);
    %     end
    %     ddp.R{i} = 10;
    % end

    % for i=1:ddp.N+1
    %     if(i <=100)
    %        ddp.W{i}= 1e-1*blkdiag(1e-2,1e-2,100,100);
    %     else
    %          % ddp.W{i}= 1e-2*blkdiag(15,5,1,1);
    %          ddp.W{i}= 1e8*blkdiag(10,10,1,1);
    %     end
    %     ddp.R{i} = 10;
    % end
    for i=1:ddp.N+1
        if(i <= 500)
           ddp.W{i}= 0.0001*blkdiag(.01,.01,10000,10000);
        else
             % ddp.W{i}= 1e-2*blkdiag(15,5,1,1);
             ddp.W{i}= 10000*blkdiag(15,5,1,1);
        end
        ddp.R{i} = .01;
    end

    % for i=1:ddp.N+1
    %     if(i <= 100)
    %        ddp.W{i}= 1e-3*blkdiag(1,1,1,1);
    %     else
    %          % ddp.W{i}= 1e-2*blkdiag(15,5,1,1);
    %          ddp.W{i}= 1e5*blkdiag(1e2,1,1,1);
    %     end
    %     ddp.R{i} = 20;
    % end

    
   
elseif Example==3
    % for i=1:ddp.N+1
    %     if(i <= 300)
    %        ddp.W{i}= 0.0001*blkdiag(.01,.01,10000,10000);
    %     else
    %          % ddp.W{i}= 1e-2*blkdiag(15,5,1,1);
    %          ddp.W{i}= 1e3*blkdiag(15,5,1,1);
    %     end
    %     ddp.R{i} = 1e3;
    % end

    for i=1:ddp.N+1
        if(i <= ddp.N)
           ddp.W{i}= 1e-1*diag([1, 1 ,100 ,100]);
        else 
           ddp.W{i}= 1e6*diag([100, 100 ,1 ,1]);
        end
        ddp.R{i} = 1e3;
    end

    % for i=1:ddp.N+1
    %     if(i <= ddp.N)
    %        ddp.W{i}= 0.0001*blkdiag(.01,.01,10,10);
    %     else
    %          % ddp.W{i}= 1e-2*blkdiag(15,5,1,1);
    %          ddp.W{i}= 1e6*blkdiag(10,10,1,1);
    %     end
    %     ddp.R{i} = 1;
    % end


 end



ddp.x0     =  prop.xinit;
ddp.x_goal = zeros(N+1,Nx);



ddp.tolerence = 1e-5;
ddp.max_iters = 1000;
ddp.alpha = 0.5;
ddp.mu = 1e-6;
ddp.alphas  = 10.^linspace(0,-3,11);

ddp.zMin =  0;

% load("U_init.mat");
% ddp.U0 = U_sim;
ddp.U0 = zeros(N,Nu); 
tic 
% [X,U,ddp]=fullDDPalgo(@fd,@derivatives,@numerical_hessian,@J,ddp,prop);
[X,U,ddp]=iLQRSolveImproved(@fd,@derivatives,@J,ddp,prop);
toc
%%
clc
close all

X_sim = zeros(N+1,Nx);
U_sim = zeros(N,Nu);

X_sim(1,:) = X(1,:) ; 

for i=1:N
    
    error = X_sim(i,:)' - X(i,:)';
    U_sim(i) = max(-10, min(10, U(i) - ddp.K{i}*error - ddp.l{i} ) );  
    % prop.dist = 0;
    % if i>=600 && i <=651 
    %     prop.dist = 200;
    % end

    X_sim(i+1,:) = (fd(X_sim(i,:)',U_sim(i),prop))' ;

end

k = prop.dt*(1:ddp.N);

figure;

% Right subplot: U_sim plot
subplot(1,2,2);

stairs(k, U_sim, 'LineWidth', 4); % Thicker line
hold on;
stairs(k, U, 'k--','LineWidth', 2); % Thicker line
% hold on;

hold off;

xlabel('$t \ (s)$',Interpreter='latex');
ylabel('$u(t)$',Interpreter='latex');
title('Control Input Over Time');
grid on;
leg1 = legend('$u$', '$u_{ref}$');
set(leg1,'Interpreter','latex');
set(gca,'fontsize',25)


% Left subplot: X_sim and X plots
subplot(1,2,1);
stairs(k, X_sim(1:end-1,1), 'b', 'LineWidth', 4); % Blue line, thicker
hold on;
stairs(k, X(1:end-1,1), 'k--', 'LineWidth', 2); % Red dashed line
hold on;
stairs(k, X_sim(1:end-1,2), 'g', 'LineWidth', 4); % Green line, thicker
hold on;
stairs(k, X(1:end-1,2), 'k--', 'LineWidth', 2); % Black dashed line
hold on;
% x = [6   6.5  6.5 6];
% y = [-20 -20 10 10];
% patch(x,y,'red','FaceAlpha',.3);
hold off;

set(gca,'fontsize',25)


xlabel('$t \ (s)$',Interpreter='latex');
ylabel('$q_0(t),q_1(t)$',Interpreter='latex');
title('State Evolution');
leg1 = legend('$q_{1}$', '$q_{ref,1}$', '$q_{2}$', '$q_{ref,2}$');
grid on;
set(leg1,'Interpreter','latex');
figure;
plot(ddp.total_costs,'b','LineWidth',2);
grid on;
xlabel('iteration(k)');
ylabel('Total Cost');
% title('State Evolution');


%%
prop.title = "SIP iLQR E="+ prop.E+"Pa";
prop.video_filename = "iLQR_"+ prop.E+"Pa";
plot_robot(X_sim,prop);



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
    prop.np = 10;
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





 function [fxx, fxu, fuu] = numerical_hessian(x, u, prop)
    eps = 1e-6;
    nx = prop.ndof * 2;
    nu = length(u);

    % Init Hessians
    fxx = zeros(nx, nx, nx);         % d²f/dx²
    fxu = zeros(nu, nx, nx);         % d²f/du dx
    fuu = zeros(nu, nu, nx);         % d²f/du²

    % Canonical basis vectors
    x_bases = eye(nx);
    u_bases = eye(nu);

    % Hessian w.r.t. state (fxx)
    for i = 1:nx
        x_tilde1 = x - eps * x_bases(:, i);
        x_tilde2 = x + eps * x_bases(:, i);

        [fx1, ~] = derivatives(x_tilde1, u, prop);
        [fx2, ~] = derivatives(x_tilde2, u, prop);

        fxx(:, :, i) = 0.5 * (fx2 - fx1) / eps;  % [Nx × Nx × i]
    end

    % Hessian w.r.t. input (fxu and fuu)
    for i = 1:nu
        u_tilde1 = u - eps * u_bases(:, i);
        u_tilde2 = u + eps * u_bases(:, i);

        [fx1, fu1] = derivatives(x, u_tilde1, prop);
        [fx2, fu2] = derivatives(x, u_tilde2, prop);

        fxu(i, :, :) = 0.5 * (fx2 - fx1) / eps;  % [Nu × Nx × Nx]
        fuu(i, i, :) = 0.5 * (fu2 - fu1) / eps;  % [Nu × Nu × Nx]
    end

    % Symmetrize second-order terms
    for k = 1:nx
        fxx(:,:,k) = 0.5 * (fxx(:,:,k) + fxx(:,:,k)');
        fuu(:,:,k) = 0.5 * (fuu(:,:,k) + fuu(:,:,k)');
    end
end














