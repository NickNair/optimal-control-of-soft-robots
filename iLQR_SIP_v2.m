%--------------------------------------------------------------------------
% Title       : Swing-Up Control of SIP using iLQR version 2
% Author      : Nikhil Nair
% Created on  : 13th Mar 2025
% Last Edited : 13th Mar 2025
% Description :
%   - This script implements swing-up control for the SIP
%     modeled using GSV approach with 2DOF (bending about y-axis).
%   - The control strategy is based on DDP without Hessians(iLQR) and 
%   **line-search and regularization are now included**
%   - The goal is to compute an optimal sequence of control inputs to swing up
%     and stabilize the pendulum in the upright position.
%--------------------------------------------------------------------------
 

clear;
clc;
close all;
addpath("utils/gvs");
addpath("controllers/");
addpath("models/");

Example = 1; % choose example number (1/2) ref. Thesis Journal
subcase = 3;
%% Properties for 2D GVS Model

% Load properties of 2D SIP model
prop.L = 1;  % Total length of the soft robot
prop.B = @(X) [0 0 ; 1 X ; zeros(4, 2)];  % Basis function for curvature modeling
prop.ndof = 2;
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
    prop.E = 4e6;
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
E = @(q, prop) equilibrium(q, prop);  % Equilibrium function
q_eq = fsolve(@(q) equilibrium(q, prop), q_eq_0);  % Solve for equilibrium
[points,~,~,~,~] = FK(q_eq, prop);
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
    ddp.N  = 300;
elseif Example==3
    ddp.N   =  1000;
    prop.dt = 0.005;
end


Nx = ddp.Nx;
Nu = ddp.Nu;
N  = ddp.N;

if Example==1
    %  works for 4e6 stiffness N = 500
    for i=1:ddp.N+1
        if(i <= 400)
           ddp.W{i}= 0.1*eye(4);
        else 
           ddp.W{i}= 1e-7*diag([1e7, 1e7 ,1e6 ,1e6]);
        end
        ddp.R{i} = 1;
    end
elseif Example==2

    % for i=1:ddp.N+1
    %     if(i <= 300)
    %        ddp.W{i}= 0.1*eye(4);
    %     else
    %          ddp.W{i}= diag([1e6, 1e6 ,1e5 ,1e5]);
    %     end
    %     ddp.R{i} = 20;
    % end
    %  works for 1e6 stiffness N = 300
    for i=1:ddp.N+1
        if(i <= 300)
           ddp.W{i}= 0.0001*blkdiag(.01,.01,10000,10000);
        else
             ddp.W{i}= 10000*blkdiag(15,5,1,1);
        end
        ddp.R{i} = .01;
    end

    % with initial guess trajectory 
    for i=1:ddp.N+1
        if(i <= 200)
           ddp.W{i}= blkdiag(1e-6,1e-6,1,1);
        else
             ddp.W{i}= 1e5*blkdiag(15,5,1,1);
        end
        ddp.R{i} = 0.1;
    end
elseif Example==3
    %  These costs work for all three subcases n=2,3,4
    for i=1:ddp.N+1
        if(i <= 1000)
           ddp.W{i}= 0.1*eye(ddp.Nx);
        else
             % ddp.W{i}= 1e-6*blkdiag(1e6*eye(prop.ndof),1e5*eye(prop.ndof));
             % ddp.W{i}  = 1e-2*blkdiag(1e7,1e6*eye(prop.ndof-1),1e5,1e4*eye(prop.ndof-1));
             ddp.W{i}  = 1e-1*blkdiag(1e7,1e6*eye(prop.ndof-1),1e5,1e4*eye(prop.ndof-1));

        end
        ddp.R{i} = 200;
    end
end




ddp.x0     =  prop.xinit;
ddp.x_goal = zeros(Nx,1);

ddp.tolerence = 1e-5;
ddp.max_iters = 1000;
ddp.alpha = 0.5;
ddp.mu = 0.1;
ddp.alphas  = 10.^linspace(0,-3,11);

ddp.zMin =  0;

% load("U_init.mat");
% ddp.U0 = U;
ddp.U0 = zeros(N,Nu); 

[X,U,ddp]=iLQRSolveImproved(@fd,@numerical_derivatives,@J,ddp,prop);

%%
clc
close all
X_sim = zeros(N+1,Nx);
U_sim = zeros(N,Nu);

X_sim(1,:) = X(1,:)  ; 
for i=1:N
    
    error = X_sim(i,:)' - X(i,:)';
    U_sim(i) = U(i) - ddp.K{i}*error - ddp.l{i};  
    X_sim(i+1,:) = (fd(X_sim(i,:)',U_sim(i),prop))' ;

end

k = 1:ddp.N;

figure;

% Right subplot: U_sim plot
subplot(1,2,2);

stairs(k, U_sim, 'LineWidth', 2); % Thicker line
hold on;
stairs(k, U, 'k--','LineWidth', 2); % Thicker line
% hold on;
xlabel('Time Step');
ylabel('Control Input');
title('Control Input Over Time');
grid on;
leg1 = legend('$u$', '$u_{ref}$');
set(leg1,'Interpreter','latex');


% Left subplot: X_sim and X plots
subplot(1,2,1);
stairs(k, X_sim(1:end-1,1), 'b', 'LineWidth', 2); % Blue line, thicker
hold on;
stairs(1:N, X(1:end-1,1), 'r--', 'LineWidth', 2); % Red dashed line
hold on;
stairs(k, X_sim(1:end-1,2), 'g', 'LineWidth', 2); % Green line, thicker
hold on;
stairs(1:N, X(1:end-1,2), 'k--', 'LineWidth', 2); % Black dashed line
hold off;

xlabel('Time Step');
ylabel('State');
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

cost = 0;
xg = ddp.x_goal;
for i=1:size(U)
    W = ddp.W{i};
    R = ddp.R{i};

    dx = X(i,:)' - xg;
    u = U(i);
    cost = cost + (0.5 * dx' * W * dx + 0.5 * u * R * u);  
end
dx = X(end,:)' - xg;
W = ddp.W{size(U)+1};
cost = cost + 0.5 * dx' * W * dx;
end



function x_next = fd(x,u,prop)

dt = prop.dt;
x_next = x + dt*dynamicsSIP(x,u,prop);

end


% TODO : Can be optimized with vectrized implementation
function [fx,fu]=numerical_derivatives(x,u,prop)

h = 1e-6;

dt = prop.dt;
f = x + dt*dynamicsSIP(x,u,prop);

dim_x = size(x,1);
dim_u = size(u,1);

fx = zeros(dim_x,dim_x);
fu = zeros(dim_u,dim_x);
% for i=1:dim_x
%     dir = zeros(dim_x,1);
%     dir(i) = 1 ;
%     fx_i = (1/h)*(x + h*dir + dt*dynamicsSIP(x + h*dir,u,prop) - f);
%     fx(i,:) = fx_i';
% end
for i=1:dim_x
    dir = zeros(dim_x,1);
    dir(i) = 1 ;
    fx_i = (1/h)*(x + dt*dynamicsSIP(x + h*dir,u,prop) - f);
    fx(i,:) = fx_i';
end
fx = eye(dim_x) + fx;
% for i=1:dim_u
%     dir = zeros(dim_u,1);
%     dir(i) = 1; 
%     fu_i = (1/h)*(x + dt*dynamicsSIP(x,u+h*dir,prop) - f);
%     fu(i,:) = fu_i';
% end
% fu = fu'

fu = [zeros(prop.ndof,1); dt*dFD_du_SIP(x,u,prop)];
fx = fx';

end





















