%--------------------------------------------------------------------------
% Title       : Swing-Up Control of Soft Inverted Pendulum (SIP) using DDP
% Author      : Nikhil Nair
% Created on  : 6th Feb 2025
% Last Edited : 7th Feb 2025
% Description :
%   - This script implements swing-up control for the Soft Inverted Pendulum (SIP)
%     modeled using Geometric Variable Strain (GVS).
%   - The control strategy is based on Classical Differential Dynamic Programming (iLQR/DDP).
%   - The goal is to compute an optimal sequence of control inputs to swing up
%     and stabilize the pendulum in the upright position.
%--------------------------------------------------------------------------


clear;
clc;
close all;
addpath("utils/gvs");
addpath("controllers/");
addpath("models/");

%% Properties for 2D GVS Model

% Load properties of 2D SIP model
prop.L = 1;  % Total length of the soft robot
prop.B = @(X) [ 0 0 0 0 ; 1 X 0 0; 0 0 1 X ; zeros(3, 4)];  % Basis function for curvature modeling
prop.ndof = 4;
prop.h = 0.01;  % Spatial discretization step size
prop.xi_star = [0; 0; 0; 1; 0; 0];  % Reference strain (desired strain)
prop.g_X_init = eye(4);  % Initial transformation matrix (identity matrix)
prop.g_X_init(:,1) = [0 ; 0 ; 1 ; 0 ];
prop.g_X_init(:,3) = [-1 ; 0 ; 0  ; 0];
prop.dist = 0;

% load("properties.mat");
% Material properties
prop.E = 1e6;  % Young's modulus (elasticity)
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
q_eq = fsolve(@(q) equilibrium(q, prop), [8;-6;0;0]);  % Solve for equilibrium
points = FK(q_eq, prop);
% Plot the robot's configuration in 3D space
% plot3(points(1, :), points(2,:), points(3, :), 'LineWidth', 4);
% axis equal;
% legend(["Nikhil Sim","SoroSim"]);
% grid on;
% 
% ylim([-1 1]);
% xlim([-1 1]);

prop.qeq =  q_eq;

prop.title = "Test Case";
prop.video_filename = "test";
q_eq2 = fsolve(@(q) equilibrium(q, prop), -[5 ;-7;7;-9 ]);
plot_robot([ q_eq' zeros(1,4); q_eq2' zeros(1,4)],prop);

%%
   


prop.xinit = [ prop.qeq ;zeros(prop.ndof,1)];
prop.qinit =  prop.qeq;

prop.dt = 0.01;


% trajectory parameters 

ddp.N  = 300;
ddp.Nx = 8;
ddp.Nu = 2;

Nx = ddp.Nx;
Nu = ddp.Nu;
N  = ddp.N;

% works for 1e6 stiffness
for i=1:ddp.N+1
    if(i <= ddp.N)
       ddp.W{i}= 0.1*eye(8);
    else 
       ddp.W{i}= diag([1e6, 1e6 ,1e6, 1e6, 1e5, 1e5 ,1e5 ,1e5]);
    end
    ddp.R{i} = 1e3*eye(2);
end

% for i=1:ddp.N+1
%     if(i <= ddp.N)
%        ddp.W{i}= 0.1*eye(8);
%     else 
%        ddp.W{i}= 1e-2*diag([1e6, 1e6 ,1e6, 1e6, 1e5, 1e5 ,1e5 ,1e5]);
%     end
%     ddp.R{i} = 1e3*eye(2);
% end
% for i=1:ddp.N+1
%     if(i <= ddp.N)
%        ddp.W{i}= 100*eye(4);
%        ddp.R{i} = 100*i;
%     else 
%        ddp.W{i}= diag([1e7, 1e7 ,1e6 ,1e6]);
%     end
%     % ddp.R{i} = 100;
% end

% works for 1e5 stiffness
% for i=1:ddp.N+1
%     if(i <= ddp.N)
%        ddp.W{i}= 0.1*eye(4);
%     else 
%        ddp.W{i}= diag([1e6, 1e6 ,1e4 ,1e4]);
%     end
%     ddp.R{i} = 100;
% end

ddp.x0     = prop.xinit;
ddp.x_goal = [ 0;0;0;0 ; 0; 0;0 ; 0];

ddp.tolerence = 1e-5;
ddp.max_iters = 1000;

U0 = -1*zeros(N,Nu); 

[X,U,Quus,Qus,Quxs,ddp]=ddpSolve(U0,ddp.x0,@fd,@numerical_derivatives,@J,ddp,prop);

%%

X_sim = zeros(N+1,Nx);
U_sim = zeros(N,Nu);

X_sim(1,:) = X(1,:) ; % max deviation from init
% X_sim(1,:) =   X(1,:) +6*[ones(1,1);zeros(7,1)]' ; % max deviation from init

for i=1:N
    
    error = X_sim(i,:)' - X(i,:)';
    U_sim(i,:) = (U(i,:)'- inv(Quus{i})*(Qus{i} + Quxs{i}*error))';  
    % else
    %     j = 200 + mod(i,100);
    %     error = X_sim(i,:)' - X(j,:)';
    %     U_sim(i) = U(j) - inv(Quus{j})*(Qus{j} + Quxs{j}*error); 
    % end
    % U_sim(i) = max([U_sim(i),-5]);
    % % U_sim(i) = min([U_sim(i),3]);
    % % if i>=N+300 && i<=N+400
    % %     prop.dist = 4.5;
    % % else
    % %     prop.dist = 0;
    % % end


    X_sim(i+1,:) = (fd(X_sim(i,:)',U_sim(i,:)',prop))' ;

end

k = 1:300;

figure;

% Right subplot: U_sim plot
subplot(1,2,2);
stairs(k, U_sim, 'LineWidth', 2); % Thicker line
xlabel('Time Step');
ylabel('Control Input');
title('Control Input Over Time');
grid on;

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
hold on;
stairs(k, X_sim(1:end-1,3), 'g', 'LineWidth', 2); % Green line, thicker
hold on;
stairs(1:N, X(1:end-1,3), 'k--', 'LineWidth', 2); % Black dashed line
hold off;

xlabel('Time Step');
ylabel('State');
title('State Evolution');
legend('q_{sim,1}', 'q_{ref,1}', 'q_{sim,2}', 'q_{ref,2}');
grid on;



%%

prop.title = "Test Case";
prop.video_filename = "3D_1e6_case";
plot_robot(X_sim,prop);

% figure;
% % Visualize the dynamic evolution of the robot
% writerObj = VideoWriter('3D_1e6.avi');
% writerObj.FrameRate = 30;
% open(writerObj);
% for i = 1:length(X_sim)-1
%     % Compute points using forward kinematics for the current state
%     points = FK(X_sim(i, 1:prop.ndof)', prop);
% 
%     % Plot the robot's configuration in 3D space
%     % if i == 1
%     %     col = 'g';
%     % elseif i==301
%     %     col='r';
%     % else
%     %     col = [.90;.90;.90];
%     % end
%     plot3(points(1, :),points(2,:), points(3, :), 'LineWidth', 150*prop.r,"MarkerSize",10); 
%     % hold on;
%     % points = FK(X(i, 1:prop.ndof)', prop);
%     % plot(points(1, :), points(3, :), 'LineWidth', 150*prop.r); 
%     % hold off;
%     title("Stiffness:  1e6 Pa ; Time:"+(prop.dt*i))
%     % axis equal;
%     xlim([-1 1]);
%     ylim([-1 1]);
%     zlim([-1 1]);
%     xlabel("X-axis");
%     ylabel("Y-axis");
%     zlabel("Z-axis");
%     % hold on;
%     % theta=0:0.01:2*pi;
%     % normal = (points(1:3,end) - points(1:3,end-1)) ;
%     % v=null(normal');
%     % radius = 0.01;
%     % points_circ=repmat(points(1:3,end),1,size(theta,2))+radius*(v(:,1)*cos(theta)+v(:,2)*sin(theta));
%     % plot3(points_cir(1,:),points_circ(2,:),points_circ(3,:),'r-');
% 
%     grid on;
%     % legend(["Rollout","Reference"])
%     % view(0,0)
%     % hold off;
%     M(i) = getframe(gcf);  % Capture the frame for animation
%     writeVideo(writerObj, M(i));
% end
% % points = FK(X_sim(1, 1:prop.ndof)', prop);
% % plot(points(1, :), points(3, :), 'LineWidth', 150*prop.r,"Color",'g'); 
% %     hold on;
% close(writerObj);




%% Functions 
function cost=J(X,U,ddp)

cost = 0;
xg = ddp.x_goal;
for i=1:size(U,1)
    W = ddp.W{i};
    R = ddp.R{i};

    dx = X(i,:)' - xg;
    u = U(i,:)';
    cost = cost + (0.5 * dx' * W * dx + 0.5 * u' * R * u);  
end
dx = X(end,:)' - xg;
W = ddp.W{size(U,1)+1};
cost = cost + 0.5 * dx' * W * dx;
end



function x_next = fd(x,u,prop)

dt = prop.dt;
x_next = x + dt*dynamics3DSIP(x,u,prop);

end

function [fx,fu]=numerical_derivatives(x,u,prop)

h = 1e-4;

dt = prop.dt;
f = x + dt*dynamics3DSIP(x,u,prop);

dim_x = size(x,1);
dim_u = size(u,1);

fx = zeros(dim_x,dim_x);
fu = zeros(dim_u,dim_x);
for i=1:dim_x
    dir = zeros(dim_x,1);
    dir(i) = 1 ;
    fx_i = (1/h)*(x + h*dir + dt*dynamics3DSIP(x + h*dir,u,prop) - f);
    fx(i,:) = fx_i';
end
for i=1:dim_u
    dir = zeros(dim_u,1);
    dir(i) = 1; 
    fu_i = (1/h)*(x + dt*dynamics3DSIP(x,u+h*dir,prop) - f);
    fu(i,:) = fu_i';
end

fu = fu';
fx = fx';

end























% % Solve the dynamics using numerical integration
% tspan =0:0.01:5;%;  % Time span for simulation
% 
% % Numerical integration using ODE solver
% options = odeset('RelTol',1e-3,'AbsTol',1e-6);% default values'RelTol',1e-3,'AbsTol',1e-6
% tic
% [t, y] = ode45(@(t, x) dynamics(x, 0.5*[ 1 1 0 0]*x ,prop), 0:0.01:5, prop.xinit,options);
% toc
% figure;
% tip_pos_err = zeros(length(y),1);
% % Visualize the dynamic evolution of the robot
% writerObj = VideoWriter('myVideo.avi');
% writerObj.FrameRate = 30;
% open(writerObj);
% for i = 1:length(y)
%     % Compute points using forward kinematics for the current state
%     points = FK(y(i, 1:prop.ndof)', prop);
%     points2 = points_time{i};
%     % Plot the robot's configuration in 3D space
%     plot(points(1, :), points(3, :), 'LineWidth', 150*prop.r); 
%     title("Time:"+(0.01*i))
%     xlim([-1 1]);
%     ylim([-1 1]);
%     zlim([-1 1]);
%     xlabel("X-axis");
%     ylabel("Y-axis");
%     zlabel("Z-axis");
%     grid on;
%     % view(0,0)
%     M(i) = getframe(gcf);  % Capture the frame for animation
%     writeVideo(writerObj, M(i));
% end
% close(writerObj);
% 
% %%
% figure;
% subplot(1,2,1);
% plot(t,tip_pos_err,"LineWidth",2);
% title("Tip Positon Error $\vert x_{Nsim} - x_{Sorosim} \vert $","Interpreter","latex");
% xlabel("time $(t)$","Interpreter","latex");
% ylabel("$\vert x_{Nsim} - x_{Sorosim} \vert $","Interpreter","latex");
% grid on;
% 
% %%
% % Solve for static equilibrium configuration
% E = @(q, prop) equilibrium(q, prop);  % Equilibrium function
% q_eq = fsolve(@(q) equilibrium(q, prop), prop.qinit);  % Solve for equilibrium
% subplot(1,2,2);
% points = FK(q_eq, prop);
% % Plot the robot's configuration in 3D space
% plot(points(1, :),points(3, :), 'LineWidth', 4);
% hold on;
% points = FK(qeq, prop);
% % Plot the robot's configuration in 3D space
% plot(points(1, :),points(3, :), 'LineWidth', 4);
% axis equal;
% legend(["Nikhil Sim","SoroSim"]);
% grid on;
% 
% ylim([-1 1]);
% xlim([-1 1]);
% %% Properties for 3D GVS Model
% % Initialize parameters for a 3D soft robot configuration
% 
% % Define physical properties of the robot
% prop2.L = 1;  % Total length of the soft robot
% prop2.B = @(X) [1, 0, 0, 0, 0, 0;
%                 0, 1, X, 0, 0, 0;
%                 0, 0, 0, 1, X, X^2;
%                 zeros(3, 6)];  % Basis function for 3D curvature modeling
% prop2.h = 0.01;  % Spatial discretization step size
% prop2.xi_star = [0; 0; 0; 1; 0; 0];  % Reference strain (desired strain)
% prop2.g_X_init = eye(4);  % Initial transformation matrix (identity matrix)
% 
% % Material properties
% prop2.E = 1e6;  % Young's modulus (elasticity)
% prop2.v = 0.5;  % Poisson's ratio
% prop2.G = prop2.E/(2*(1+prop2.v));  % Shear modulus (rigidity)
% prop2.r = 0.03;
% Jy = (pi/4)*prop2.r^4;
% Jz = Jy;
% Jx = Jy + Jz;
% A  = pi*prop2.r^2;
% prop2.M_bar = 1e3 * diag([Jx, Jy,Jz, A, A ,A]);  % Screw inertia density matrix
% prop2.Sigma = diag([prop2.G*Jx, prop2.E*Jy, prop2.E*Jz, A*prop2.E, A*prop2.G, A*prop2.G]);
% prop2.Upsilon = 1e4 * diag([Jx, 3*Jy, 3*Jz, 3*A, A, A]);
% prop2.K = computeK(prop2);  % Stiffness matrix
% prop2.D = computeD(prop2);  % Damping matrix
% prop2.G_bar = [0; 0; 0; 0; 0; -9.81];  % External load (gravity vector)
% 
% % Solve the dynamics using numerical integration
% tspan = [0 5];  % Time span for simulation
% y0 = zeros(12,1); %[1e-1 * eye(6, 1); 1e-2 * eye(6, 1)];  % Initial condition for state variables
% 
% % Numerical integration using ODE solver
% [t, y] = ode45(@(t, x) dynamics(x, prop2), 0:0.01:5, y0);
% 
% % Visualize the dynamic evolution of the robot
% figure;
% for i = 1:length(y)
%     % Compute points using forward kinematics for the current state
%     points = FK(y(i, 1:6)', prop2);
% 
%     % Plot the robot's configuration in 3D space
%     plot3(points(1, :), points(2, :), points(3, :), 'LineWidth', 8);
%     axis equal;
%     xlim([-1 1]);
%     ylim([-1 1]);
%     zlim([-1 1]);
%     xlabel("X-axis");
%     ylabel("Y-axis");
%     zlabel("Z-axis");
%     grid on;
%     M2(i) = getframe(gcf);  % Capture the frame for animation
% end