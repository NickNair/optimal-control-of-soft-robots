%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Script to Test Dynamics of GVS Model       %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This script simulates the dynamics of a Geometrically Variable Soft (GVS) model
% in 2D and visualizes its shape using forward kinematics (FK).

clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('RSIP');

% addpath("models/SIP/utils");

%% Properties for GVS Model
prop.analytical = 1;
prop.dt = 0.01;
prop.L = 1.0;  % Total length of the soft robot
% prop.B_soft = @(X) (1/prop.L) * [0 0 0 ; 
%                     1 X X^2
%                     0 0 0 ;
%                     zeros(3,3)]; 
prop.B_soft = @(X) (1/prop.L) *  B_LegendrePolynomial(X,[0 1 0 0 0 0], [ 0 2 0 0 0 0]); 

% prop.B_soft = @(X) [ 0 0 0 0 0;
% 1 (2*X - 1) (6*X.^2 - 6*X  + 1) (20*X.^3 - 30*X.^2 + 12*X - 1) (70*X.^4 -140*X.^3 + 90*X.^2 - 20*X + 1);          % p4(X) = 70X^4 – 140X^3 + 90X^2 – 20X + 1
% zeros(4, 5)];

prop.B_joint = [ 0 1 0 0 0 0]';
prop.ndof = 4;
prop.h = 0.01;  % Spatial discretization step size
prop.xi_star_soft = [0; 0; 0; 1; 0; 0];
prop.xistar_joint = [0; 0; 0; 0; 0; 0];
prop.g_X_init = eye(4);
prop.g_X_init(:,1) = [0; 0; 1; 0];
prop.g_X_init(:,3) = [-1; 0; 0; 0];
% Material properties
prop.E = 2.2069e7;  % Young's modulus
prop.v = 0.5;  % Poisson's ratio
prop.G = prop.E / (2 * (1 + prop.v));  % Shear modulus
prop.r = 0.03;
Jy = (pi/4) * prop.r^4;
Jz = Jy;
Jx = Jy + Jz;
A = pi * prop.r^2;
prop.M_bar =  3546.6 * diag([Jx, Jy, Jz, A, A, A]);
prop.Sigma = diag([prop.G*Jx, prop.E*Jy, prop.E*Jz, A*prop.E, A*prop.G, A*prop.G]);
prop.Upsilon = 2e4 * diag([Jx, 3*Jy, 3*Jz, 3*A, A, A]);
prop.K = computeK(prop);
prop.D = computeD(prop);
prop.G_bar = [0; 0; 0; 0; 0; -9.81];

prop.xinit = zeros(prop.ndof * 2, 1);
% prop.xinit =    [-0.0000
%                 1.5708;
%                 0.0000;
%                 0.0000;
%                -0.0000; zeros(5,1)];
prop.qinit = zeros(prop.ndof, 1);


q_eq = fsolve(@(q) equilib(q, 0, prop), [-pi/2; 3.0 ; 0; 0; 0 ]);  % Solve equilibrium

q_eq


prop.dt = 0.001;
prop.title = "";
prop.video_filename = "RSIP" + prop.E + "Pa";
timestep = [1 100 150 300];
prop.video = 0;
% figure('Position', [100, 100, 1200, 800])  % Large figure window
% subplot(2,3,5)
plot_robot(q_eq', prop, 1);


%% === DDP Setup ===

prop.dt = 0.01;
ddp.Nx = prop.ndof * 2;
ddp.Nu = 1;
ddp.N = round(4 / prop.dt);
Nx = ddp.Nx; Nu = ddp.Nu; N = ddp.N;

% Initial states
ddp.xinit = [pi;zeros(2*prop.ndof-1,1)];
% ddp.xinit = [pi;0.1*rand(6,1);zeros(prop.ndof,1)];

ddp.x0 = ddp.xinit;
ddp.x_goal = zeros(N+1, Nx);
% for i=1:N+1
%    ddp.x_goal(i,:) =[pi/4;-3;0;zeros(prop.ndof,1)]';
% end

% cost = QuadraticCost( ...
%     0.1 * blkdiag(1, 1, 1, 1), ...
%     1, ...
%     1e5 * blkdiag(15, 5, 1, 1), ...
%     ddp.x_goal, ...
%     zeros(N, Nu), ...
%     0);

% Cost Function
% cost = QuadraticCost( ...
%     0.1 * blkdiag(0.01, 0.01, 1, 1), ...
%     1, ...
%     1e5 * blkdiag(15, 5, 1, 1), ...
%     ddp.x_goal, ...
%     zeros(N, Nu), ...
%     100);
% 
cost = QuadraticCost( ...
    0.1 * blkdiag(5, 5, 5, 5, 5, 5,5, 5 ), ...
    1, ...
    1e6* blkdiag(10, 10, 10,10,1, 1,1, 1), ...
    ddp.x_goal, ...
    zeros(N, Nu), ...
    0);

% Hx = [ H zeros(2,2); zeros(2,2) H ] ;

% cost = QuadraticCost( ...
%     1e-4 * Hx' * blkdiag(1, 1, 1, 1) * Hx, ...
%     1, ...
%     1e4 * Hx' * blkdiag(2,2, 1, 1) * Hx, ...
%     ddp.x_goal, ...
%     zeros(N, Nu), ...
%     10);

% 1e5 
% cost = QuadraticCost( ...
%     0.0001 * Hx' *  blkdiag(5, 5, 10000, 10000) * Hx, ...
%     1, ...
%     1e4 * Hx' *blkdiag(20, 10, 1, 1) * Hx, ...
%     ddp.x_goal, ...
%     zeros(N, Nu), ...
%     1);
% 
% 1e4
% cost = QuadraticCost( ...
%     0.0001 * Hx' *  blkdiag(5, 5, 10000, 10000) * Hx, ...
%     1e3, ...
%     1e6 * Hx' *blkdiag(20, 10, 1, 1) * Hx, ...
%     ddp.x_goal, ...
%     zeros(N, Nu), ...
%     1);

% cost = QuadraticCost( ...
%     0.1 * Hx' *  blkdiag(5, 5, 5, 5) * Hx, ...
%     1e3, ...
%     1e6 * Hx' *blkdiag(20, 10, 1, 1) * Hx, ...
%     ddp.x_goal, ...
%     zeros(N, Nu), ...
%     100);

% DDP options
ddp.tolerence = 1e-5;
ddp.max_iters = 1000;
ddp.alpha = 0.5;
ddp.mu = 1e-6;
ddp.alphas = 10.^linspace(0, -3, 11);
ddp.zMin = 0;
ddp.U0 = zeros(N, Nu);
% load("1e4_U_cost.mat");
% ddp.U0 = U;
% load("U_init.mat");
% ddp.U0 = U;
% ddp.U0(1:200,Nu) = U;

fd = @(x, u) x + prop.dt * dynamicsRSIP(x, u, prop);
derivatives = @(x, u) compute_derivatives(x, u, prop);

% Solve DDP
% ddp.use_ddp = 0;
% tic;
% [X, U, ddp] = DDPsolver(fd, derivatives, cost, ddp);
% toc;

%% === Closed-Loop Simulation ===
tic
cost_mpc = QuadraticCost( ...
    0.1 * blkdiag(eye(2*prop.ndof)), ...
    1, ...
    1e6 * blkdiag(10*eye(prop.ndof),1*eye(prop.ndof)), ...
     [zeros(1001, prop.ndof) zeros(1001, prop.ndof)], ...
    zeros(1000, Nu), ...
    0);

ddp.x_goal = [zeros(1001, prop.ndof) zeros(1001, prop.ndof)];ddp.N = 1000;

ddp.U0 = zeros(1000,1);
ddp.max_iters = 1;
clc; close all;
X_sim = zeros(N+1, Nx);
U_sim = zeros(N, Nu);
X_sim(1,:) = ddp.xinit;

for i = 1:N
    % err = X_sim(i,:)' - X(i,:)';
    % U_sim(i) = U(i)  - ddp.K{i} * err - ddp.l{i};

    [X, U, ddp] = DDPsolver(fd, derivatives, cost_mpc, ddp);
    % U(1) = max( -10, min(U(1), ) )
    X_sim(i+1,:) = (fd(X_sim(i,:)', U(i)))';
    X_sim(i+1,:) 
    U_sim(i) = U(1);
    U(1)
    ddp.x0 = X_sim(i+1,:);
    ddp.U0 = [U(2:end);0];
    % if norm(X_sim(i,1:2)') < 1e-2
    %       break
    %       disp("whaa")
    % end
end
toc
%% === Closed-Loop Simulation ===

clc; close all;
N=2000
Nx  = 8

X_sim = zeros(N+1, Nx);
% U_sim = zeros(N, Nu);
X_sim(1,:) = [pi zeros(1,7)];
for i = 1:N
    % err = X_sim(i,:)' - X(i,:)';)
    % U_sim(i) = U(i)  - ddp.K{i} * err - ddp.l{i};
    X_sim(i+1,:) = (fd(X_sim(i,:)', U_sim(i)))';
end

%%
% Plot Control & States
k = prop.dt*(1:2000);

figure;
subplot(1,2,2);
stairs(k, U_sim, 'LineWidth', 4); hold on;
xlabel('$t \ (s)$','Interpreter','latex');
ylabel('$u(t)$','Interpreter','latex');
title('Control Input Over Time');
legend({'$u$', '$u_{ref}$'}, 'Interpreter','latex');
grid on; set(gca,'FontSize',25);

subplot(1,2,1);
stairs(k(1:500), X_sim(1:500,1), 'b', 'LineWidth', 4); hold on;
stairs(k(1:500), X_sim(1:500,2), 'r', 'LineWidth', 4); hold on;
stairs(k(1:500), X_sim(1:500,3), 'g', 'LineWidth', 4); hold on;
stairs(k(1:500), X_sim(1:500,4), 'LineWidth', 4, 'Color',[0 1 1]);
xlabel('$t \ (s)$','Interpreter','latex');
ylabel('$q_1(t),q_2(t),q_3(t),q_4(t)$','Interpreter','latex');
title('State Evolution');
legend({'$q_1$', '$q_2$', '$q_3$', '$q_4$'}, 'Interpreter','latex');
grid on; set(gca,'FontSize',25);

% Cost plot
% figure;
% plot(ddp.total_costs, 'b', 'LineWidth', 2);
% xlabel('Iteration (k)');
% ylabel('Total Cost');
% grid on;

%% 
% Robot visualization
data = readmatrix(data_path('trajectory_.csv'));
% % % % Extract state and control
X_sim = data(:, 2:end-1);  % q1, q2, q1d, q2d
U_sim = data(:, end);    % control input
% load("X.mat");
% X(:,1) = -X(:,1) + pi/2;
prop.dt = 0.01;
prop.title = "";
prop.video_filename = "RSIP";
timestep = [1 100 150 300];
prop.video = 1;
% figure('Position', [100, 100, 1200, 800])  % Large figure window
% subplot(2,3,5)
plot_robot(X_sim, prop, 1:1:1499);
% hold on;
% plot_robot(X, t_real, prop, 220*25);
%%
% Xs = smooth_savgol(X, 0.01, 30,2)
Xs = movmean(X , 1)
Xs_sim = movmean(X_sim, 50)
% plot(t_real(1:3:6000),Xs_sim(1:2000,1),'r');hold on;
% plot(t_real(1:3:6000),X(40*25:2.5:40*25+4999,1),'b');
% hold on;
for i=1:4
subplot(2,2,i)
plot(t_real(1:3:6000),Xs_sim(1:2000,i),'r');hold on;
if i==4 
    plot(t_real(1:3:6000),-X(40*25:2.5:40*25+4999,i),'b');
else
   plot(t_real(1:3:6000),X(40*25:2.5:40*25+4999,i),'b');
end
end


lw = 2;                                    % line width
state_names = {'q_0','q_1','q_2','q_3'};   % labels for subplots

time = t_real(1:3:6000);                   % common time vector (length 2000)
exp_idx = 40*25 : 40*25+4999;              % your experimental slice (length 5000)
% (kept exactly as you had it; if needed, adjust to match 'time' length)

figure('Color','w');
for i = 1:4
    subplot(2,2,i); hold on; grid on; box on;

    % Experimental (OptiTrack) in RED
    exp_sig = X(exp_idx, i);
    if i == 4
        exp_sig = -exp_sig;                % your sign flip for the 4th state
    end

    if i==4 
    plot(t_real(1:3:6000),-X(40*25:2.5:40*25+4999,i),'r-', 'LineWidth', lw, ...
        'DisplayName', 'Experimental (OptiTrack)');
        else
   plot(t_real(1:3:6000),X(40*25:2.5:40*25+4999,i),'r-', 'LineWidth', lw, ...
        'DisplayName', 'Experimental (OptiTrack)');
    end

    % plot(time, exp_sig(1:numel(time)), 'r-', 'LineWidth', lw, ...
    %     'DisplayName', 'Experimental (OptiTrack)');

    % Simulation (NMPC) in BLUE
    % plot(time, Xs_sim(1:numel(time), i), 'b-', 'LineWidth', lw, ...
    %     'DisplayName', 'Simulation (NMPC)');
    hold on;
    plot(t_real(1:3:6000),Xs_sim(1:2000,i),'b-', 'LineWidth', lw, ...
        'DisplayName', 'Simulation (NMPC)');


    xlabel('Time (s)');
    ylabel(state_names{i});
    title(state_names{i});

    % Per-subplot legend (or comment this and keep only one legend globally)
    legend('Location','best',"FontSize",13);
    set(gca,'FontSize',20,'LineWidth',1.2);
end
sgtitle('State Trajectories: Experimental vs. Simulation','FontSize',30,'FontWeight','bold');
function Xs = smooth_savgol(X, dt, win_sec, poly)
% X: Nx4, dt: sample time, win_sec: ~0.1–0.3 of motion timescale, poly: 3–5
[N,D] = size(X);  Xs = zeros(N,D);
w = max(3, 2*floor(0.5*round(win_sec/dt))+1);   % odd window length
for i = 1:D
    Xs(:,i) = sgolayfilt_fallback(X(:,i), poly, w);
end
end

function y = sgolayfilt_fallback(x, poly, w)
    % x: column vector, poly: 2–5, w: odd window length
    assert(mod(w,2)==1,'Window length must be odd.');
    m = (w-1)/2;
    t = (-m:m)';                       % sample offsets
    A = zeros(w, poly+1);
    for i = 0:poly, A(:,i+1) = t.^i; end
    c = A * ((A.'*A)\[1; zeros(poly,1)]);  % smoothing coeffs
    y = conv(x, flipud(c), 'same');    % symmetric, centered
end

%% === Helper Function: Derivatives ===

function [fx, fu] = compute_derivatives(x, u, prop)
    dt = prop.dt; ndof = prop.ndof;
    q = x(1:ndof); qd = x(ndof+1:end);

    xd = dynamicsRSIP(x, u, prop);
    qdd = xd(ndof+1:end);
    [fx,fu]=dynamicsGradientRSIP(q,qd,qdd,u,prop);
end



%% Solve the dynamics using numerical integration
% tspan = 0:0.01:5;
% options = odeset('RelTol', 1e-3, 'AbsTol', 1e-6);
% tic
% [t, y] = ode45(@(t, x) dynamicsRSIP(t, x, prop), tspan, prop.xinit, options);
% toc

%% Visualization
% figure;
% % Visualize the dynamic evolution of the robot
% writerObj = VideoWriter('RSIP.avi');
% writerObj.FrameRate = 30;
% open(writerObj);
% tip_pos_err = zeros(length(y), 1);
% for i = 1:length(y)
%     points = FK(y(i, 1:(3 + prop.ndof))', prop);
%     plot(points(1, :), points(3, :), 'LineWidth', 150 * prop.r);
%     hold off;
%     title("Time:" + (0.01 * i));
%     axis equal;
%     xlim([-1 1]); ylim([-1 1]); zlim([-1 1]);
%     legend(["Nikhil Sim", "SoroSim"]);
%     xlabel("X-axis"); ylabel("Y-axis"); zlabel("Z-axis");
%     grid on;
%     M(i) = getframe(gcf);
%     writeVideo(writerObj, M(i));
% end
% close(writerObj);
% 
% %% Plot Tip Position Error
% figure;
% subplot(1, 2, 1);
% plot(t, tip_pos_err, 'LineWidth', 2);
% title("Tip Position Error |x_{Nsim} - x_{Sorosim}|");
% xlabel("time (t)"); ylabel("|x_{Nsim} - x_{Sorosim}|");
% grid on;
% 
% %% Static Equilibrium Configuration
% q_intit = rand(5,1);
% q_intit = [2.1707
%    -0.1073;
%     2.1707;
%     0.0000;
%    -0.0000];
% q_eq = fsolve(@(q) equilibrium(q, prop), q_intit);
% subplot(1, 2, 2);
% points = FK(q_eq, prop);
% plot(points(1, :), points(3, :), 'LineWidth', 4);
% hold on;
% plot(points_eq(1, :), points_eq(3, :), 'LineWidth', 4);
% axis equal;
% legend(["Nikhil Sim", "SoroSim"]);
% grid on;
% xlim([-1 1]); ylim([-1 1]);