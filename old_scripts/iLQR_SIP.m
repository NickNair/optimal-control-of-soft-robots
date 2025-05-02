%--------------------------------------------------------------------------
% Title       : Swing-Up Control of SIP using iLQR version 1 
% Author      : Nikhil Nair
% Created on  : 6th Feb 2025
% Last Edited : 13th Mar 2025
% Description :
%   - This script implements swing-up control for the SIP
%     modeled using GSV approach with 2DOF (bending about y-axis).
%   - The control strategy is based on DDP without Hessians(iLQR) and line
%   seach and regularization are also omiited
%   - The goal is to compute an optimal sequence of control inputs to swing up
%     and stabilize the pendulum in the upright position.
%--------------------------------------------------------------------------
 

clear;
clc;
close all;
addpath("utils/gvs");
addpath("controllers/");
addpath("models/");

Example = 1 ; % choose example number (1/2) ref. Thesis Journal

%% Properties for 2D GVS Model

% Load properties of 2D SIP model
prop.L = 1;  % Total length of the soft robot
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
if Example == 1
    prop.E = 4e6;
else 
    prop.E = 1e6;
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
q_eq = fsolve(@(q) equilibrium(q, prop), [8;-6]);  % Solve for equilibrium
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

% fd(1e185*ones(4,1),1e8,prop)
%%
% trajectory parameters 

if Example==1
    ddp.N  = 500;
    ddp.alpha = 0.5;
else
    ddp.N  = 300;
    ddp.alpha = 0.1;
end

ddp.Nx = 4;
ddp.Nu = 1;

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
else 
    %  works for 1e6 stiffness N = 300
    for i=1:ddp.N+1
        if(i <= 300)
           ddp.W{i}= 0.1*eye(4);
        else
             ddp.W{i}= diag([1e6, 1e6 ,1e5 ,1e5]);
        end
        ddp.R{i} = 20;
    end

end




ddp.x0     =  prop.xinit;
ddp.x_goal = [ 0 ; 0 ; 0 ; 0];

ddp.tolerence = 1e-5;
ddp.max_iters = 1000;

U0 = -1*zeros(N,Nu); 

[X,U,Quus,Qus,Quxs,ddp]=iLQRSolve(U0,ddp.x0,@fd,@numerical_derivatives,@J,ddp,prop);

%%

X_sim = zeros(N+1,Nx);
U_sim = zeros(N,Nu);

X_sim(1,:) = X(1,:) ; 

for i=1:N
    
    error = X_sim(i,:)' - X(i,:)';
    U_sim(i) = U(i) - inv(Quus{i})*(Qus{i} + Quxs{i}*error);  
 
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

function [fx,fu]=numerical_derivatives(x,u,prop)

h = 1e-4;

dt = prop.dt;
f = x + dt*dynamicsSIP(x,u,prop);

dim_x = size(x,1);
dim_u = size(u,1);

fx = zeros(dim_x,dim_x);
fu = zeros(dim_u,dim_x);
for i=1:dim_x
    dir = zeros(dim_x,1);
    dir(i) = 1 ;
    fx_i = (1/h)*(x + h*dir + dt*dynamicsSIP(x + h*dir,u,prop) - f);
    fx(i,:) = fx_i';
end
for i=1:dim_u
    dir = zeros(dim_u,1);
    dir(i) = 1; 
    fu_i = (1/h)*(x + dt*dynamicsSIP(x,u+h*dir,prop) - f);
    fu(i,:) = fu_i';
end

fu = fu';
fx = fx';

end





















