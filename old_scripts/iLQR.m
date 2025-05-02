

clear;
clc;
close all;
addpath("utils/gvs");
addpath("controllers/");
addpath("models/SIP");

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
prop.E = 1e6;

  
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

q_eq_0 = [8;-6];

q_eq = fsolve(@(q) equilibrium_nonzero_tau(q, 0, prop), q_eq_0);  % Solve for equilibrium

[points,~,~,~,~] = FK(q_eq ,prop);

% [points,~,~,~,~] = FK([13;-23] ,prop);

% Plot the robot's configuration in 3D space
plot(points(1, :),points(3, :), 'LineWidth', 4);
axis equal;
% legend(["Nikhil Sim","SoroSim"]);
grid on;

ylim([-1 1]);
xlim([-1 1]);

prop.qeq =  q_eq;

%%


prop.xinit = [ prop.qeq ;ones(prop.ndof,1)];

prop.qinit =  prop.qeq;

prop.dt = 0.01;
ddp.Nx = prop.ndof * 2;
ddp.Nu = 1;

% trajectory parameters 


prop.dt = 1e-2;
ddp.N   = round(3/prop.dt);


Nx = ddp.Nx;
Nu = ddp.Nu;
N  = ddp.N;

% for i=1:ddp.N+1
%         if(i <= 400)
%            ddp.W{i}= 0.0001*blkdiag(.01,.01,10000,10000);
%         else
%              % ddp.W{i}= 1e-2*blkdiag(15,5,1,1);
%              ddp.W{i}= 1e6*blkdiag(15,5,1,1);
%         end
%         ddp.R{i} = 1;
% end

% for i=1:ddp.N+1
%     if(i <= ddp.N)
%        ddp.W{i}= 1e-8*diag([1, 1 ,1 ,1]);
%     else 
%        ddp.W{i}= 1e6*diag([100,100 ,1,1]);
%     end
%     ddp.R{i} = 1;
% end

ddp.x0     =  prop.xinit;
ddp.x_goal = zeros(N+1,Nx);

Nu = 1;
cost = QuadraticCost(0.0001*blkdiag(.01,.01,10000,10000),1, 1e6*blkdiag(15,5,1,1), ddp.x_goal,zeros(N, Nu));
% cost = CostTaskSpace( ...
%     1e-1 * diag([1, 0, 1]),       ...     % Qp     (task-space running): softer
%     1e-1  * diag([1, 1, 1, 1]),...     % Qx     (state running): more positional tracking
%     1e-2  * eye(Nu),               ...     % R      (control effort): allow more actuation
%     1e1   * diag([1, 0, 1]),       ...     % Qp_f   (tip upright)
%     1e6   * diag([15, 5, 1, 1]), ...     % Qx_f   (position + velocity matching)
%     [0; 0; 1],                     ...     % tip goal
%     ddp.x_goal,                   ...
%     zeros(N, Nu),                 ...
%     @(x) tipPosition(x(1:2), prop) ...
% );


ddp.tolerence = 1e-5;
ddp.max_iters = 1000;
ddp.alpha = 0.5;
ddp.mu = 1e-6;
ddp.alphas  = 10.^linspace(0,-3,11);

ddp.zMin =  0;

% load("U_init.mat");
% ddp.U0 = U;
ddp.U0 =  zeros(N,Nu); 
tic 
% [X,U,ddp]=fullDDPalgo(@fd,@derivatives,@numerical_hessian,@J,ddp,prop);
ddp.use_ddp = 0;
[X,U,ddp]=DDPsolver(@fd,@derivatives,cost,ddp,prop);
toc
%%
clc
close all



X_sim = zeros(N+1,Nx);
U_sim = zeros(N,Nu);

X_sim(1,:) = X(1,:) ; 

for i=1:N
    
    error = X_sim(i,:)' - X(i,:)';
    U_sim(i) = U(i) - ddp.K{i}*error - ddp.l{i} ; 
    % U_sim(i) = max(-15, min(15, U(i) - ddp.K{i}*error - ddp.l{i} ) );  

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


function x_next = fd2(x,u,prop)

h = prop.dt;
x_dot = dynamicsSIP(x,u,prop);
k0 = x_dot;
k1 = dynamicsSIP(x + 0.5*h*k0,u,prop);
k2 = dynamicsSIP(x + 0.5*h*k1, u,prop);
k3 = dynamicsSIP(x + h*k2, u,prop);

% Update State
x_next = x + (h/6)*(k0 + 2*k1 + 2*k2 + k3);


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

function [fx, fu] = discretized_gradients(x, u, prop)


    %% Compute Analytical Derivatives (Continous System)
    [fx_continous, fu_continous] = analytical_derivatives(x, u, prop);
    xdot = dynamicsSIP(x,u,prop);
    h = prop.dt;

    %% Gradients of the Discretized System
   
            k0 = xdot;  % xdot = f(x, u) | Continous
            k1 = dynamicsSIP( x + 0.5*h*k0, u,prop);
            k2 = dynamicsSIP( x + 0.5*h*k1, u, prop);
            k3 = dynamicsSIP( x + h*k2, u, prop);

            % Compute Analytical Derivatives of i_th k
            % Init
            k0x = fx_continous;
            k0u = fu_continous;

            % k-ith
            [k1x, k1u] = analytical_derivatives(x + 0.5*h*k0, u,prop);
            [k2x, k2u] = analytical_derivatives( x + 0.5*h*k1, u,prop);
            [k3x, k3u] = analytical_derivatives(x + h*k2, u,prop);

            % Chain Rule Correction (Input) | diff_u(x_k + 0.5*h*k0(u))
            k1u = k1u + 0.5*h*k1x*k0u;
            k2u = k2u + 0.5*h*k2x*k1u;
            k3u = k3u + h*k3x*k2u;

            % Chain Rule Correction (State) | diff_x(x_k + 0.5*h*k0) = 
            % = eye() + 0.5*h*k0x.
            Nx = prop.ndof/2;
            k1x = k1x*(eye(Nx) + 0.5*h*k0x);
            k2x = k2x*(eye(Nx) + 0.5*h*k1x);
            k3x = k3x*(eye(Nx) + h*k2x);

            % Rewrite Gradients
            fx = eye(Nx) + (h/6)*(k0x + 2*k1x + 2*k2x + k3x);
            fu = (h/6)*(k0u + 2*k1u + 2*k2u + k3u);
        

end


function [fx, fu] = analytical_derivatives(x, u, prop)
        q    = x(1:prop.ndof);
        qd   = x(prop.ndof +1:2*prop.ndof);
        xd = dynamicsSIP(x,u,prop);
        qdd= xd(prop.ndof+1:end);
        
        [dFD_dq,dFD_dqd,dFD_du]=dynamicsGradientSIP(q,qd,qdd,u,prop);
        

        %% Gradients
        fx =[ zeros(prop.ndof,prop.ndof) eye(prop.ndof); 
                    dFD_dq           dFD_dqd   ];

% fu = dfd_du = dt * df_du = [ 0 ; dFD_du ]; FD = M^(-1) ( ..... )
        fu = [  zeros(prop.ndof,1); 
                dFD_du];

        %% Implement discretization
        % fx = eye(obj.nx) + fx*dt;
        % fu = fu*dt;
end


function H = numericalHessian(f, x)
% Computes the full Hessian tensor of a vector-valued function f at x
% f: R^n -> R^m
% Output: H is (m x n x n), where H(i,:,:) is the Hessian of f_i

x = x(:);  % ensure column vector
n = length(x);
fx = f(x);
m = length(fx);
H = zeros(m, n, n);

h = 1e-6;

for i = 1:n
    for j = 1:n
        x_ijp = x;
        x_ijm = x;
        x_ipj = x;
        x_imj = x;

        x_ijp(i) = x_ijp(i) + h;
        x_ijp(j) = x_ijp(j) + h;

        x_ijm(i) = x_ijm(i) + h;
        x_ijm(j) = x_ijm(j) - h;

        x_ipj(i) = x_ipj(i) - h;
        x_ipj(j) = x_ipj(j) + h;

        x_imj(i) = x_imj(i) - h;
        x_imj(j) = x_imj(j) - h;

        df = (f(x_ijp) - f(x_ijm) - f(x_ipj) + f(x_imj)) / (4*h^2);

        for k = 1:m
            H(k, i, j) = df(k);
        end
    end
end
end















