%% test_synth_id.m
% Synthetic-data test for nonlinear ID (fmincon)
% - Generates a persistently exciting input
% - Simulates the model with known params
% - Calls identify_params(...) to recover them

clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('SoftRigid');


%% ------------------------ Ground-truth parameters -----------------------
theta_true = struct( ...
    'E',        1.2e6, ...    % Young's modulus [Pa]
    'd',        8.0e3, ...    % viscous factor
    'mrigid',   0.85,  ...    % rigid link mass [kg]
    'Lrigid',   0.28,  ...    % rigid link length [m]
    'r_rigid',  0.055  ...    % rigid link radius [m]
);

%% --------------------------- Model scaffold -----------------------------
% Base prop (geometry not identified here except rigid link)
prop = struct();
prop.analytical = 0;
prop.L = 1;
prop.B_soft  = @(X) [0 0; 0 0; 1 X; zeros(3, 2)];
prop.B_joint = [0 0 1 0 0 0]';
prop.ndof = 3;
prop.h = 0.01;
prop.xi_star_soft = [0; 0; 0; 1; 0; 0];
prop.xistar_joint = [0; 0; 0; 0; 0; 0];
prop.g_X_init = eye(4);
prop.g_X_init(:,1) = [0; 0; 1; 0];
prop.g_X_init(:,3) = [-1; 0; 0; 0];

% Soft section baseline radius (fixed in this ID)
prop.r = 0.03;
prop.v = 0.5;

% Inject truth into prop and rebuild derived stuff
prop.E       = theta_true.E;
prop.d       = theta_true.d;
prop.G       = prop.E / (2*(1+prop.v));
Jy = (pi/4) * prop.r^4; Jz = Jy; Jx = Jy + Jz; A = pi * prop.r^2;
prop.M_bar   = 1e3 * diag([Jx, Jy, Jz, A, A, A]);
prop.Sigma   = diag([prop.G*Jx, prop.E*Jy, prop.E*Jz, A*prop.E, A*prop.G, A*prop.G]);
prop.Upsilon = prop.d * diag([Jx, 3*Jy, 3*Jz, 3*A, A, A]);
prop.K = computeK(prop);
prop.D = computeD(prop);
prop.G_bar = [0; 0; 0; 0; 0; -9.81];

% Rigid link truth
prop.mrigid  = theta_true.mrigid;
prop.Lrigid  = theta_true.Lrigid;
prop.r_rigid = theta_true.r_rigid;
prop.M_rlink = rigidInertia(prop.mrigid, prop.Lrigid, prop.r_rigid);

%% ----------------------- Input and simulation grid ----------------------
Tf = 6.0;                        % total time [s]
dt = 0.01;
t_meas = (0:dt:Tf).';
N  = numel(t_meas);

% === CONTROL DIMENSION ===
% If your dynamics expect a single input (most Furuta-like setups), set NU=1.
% If you need more inputs, change NU and the u_of_t definition accordingly.
NU = 1;

% Persistently exciting input (chirp + steps + noise)
u_amp = 0.8;  f0 = 0.1; f1 = 3.0;  % Hz
u_chirp = u_amp * sin(2*pi*(f0*t_meas + (f1-f0)/(2*Tf).*t_meas.^2));
u_steps = 0.3 * ( sign(sin(2*pi*0.5*t_meas)) + 0.5*sign(sin(2*pi*0.8*t_meas)) );
rng(7);
u_noise = 0.05*randn(N,1);
U_meas = u_steps ;
if NU > 1
    % example for 2 inputs (second is phase-shifted/attenuated)
    U_meas = [U_meas, 0.6*sin(2*pi*(f0* t_meas + 0.7*(f1-f0)/(2*Tf).*t_meas.^2 + 0.4))];
end

% Interpolant for the ODE
u_of_t = @(t) interp1(t_meas, U_meas, t, 'linear', 'extrap');

%% ------------------------------ Simulate -------------------------------
% initial condition (use your equilibrium or measured initial)
q_eq = [0; 8.5879; -11.5744];   % radians (example)
x0 = [q_eq; zeros(prop.ndof,1)]; % [q; dq]

odeopt = odeset('RelTol',1e-3,'AbsTol',1e-6,'MaxStep',dt);
dyn_true = @(t,x) dynamicsSoftFuruta(x, u_of_t(t), prop);

[t_sim, X_clean] = ode45(dyn_true, t_meas, x0, odeopt);

% Add small measurement noise (you can set to 0 to test noise-free)
pos_noise_std = 2e-3;     % rad (or state units)
vel_noise_std = 1e-2;     % rad/s (or state units)
X_meas = X_clean;
% X_meas(:,1:prop.ndof)           = X_meas(:,1:prop.ndof)           + pos_noise_std*randn(size(X_meas,1), prop.ndof);
% X_meas(:,prop.ndof+1:2*prop.ndof)=X_meas(:,prop.ndof+1:2*prop.ndof)+ vel_noise_std*randn(size(X_meas,1), prop.ndof);

%% -------------------------- Run identification -------------------------
results = identify_params(t_meas, X_meas, U_meas);

disp(' '); disp('Ground truth vs estimate:');
names = ["E","d","mrigid","Lrigid","r_rigid"].';
truth = [theta_true.E; theta_true.d; theta_true.mrigid; theta_true.Lrigid; theta_true.r_rigid];
Tcmp = table(names, truth, results.theta_hat, 'VariableNames', {'param','truth','estimate'});
disp(Tcmp);

% quick overlay plot
figure('Name','Synthetic ID check');
for i = 1:size(X_meas,2)
    subplot(size(X_meas,2),1,i);
    plot(t_meas, X_meas(:,i), 'k-', 'LineWidth',1.0); hold on;
    plot(results.sim.t, results.sim.X(:,i), 'r--', 'LineWidth',1.0);
    grid on; ylabel(sprintf('x_%d',i));
    if i==1, title('Measured (noisy) vs. Simulated with identified params'); end
    if i==size(X_meas,2), xlabel('Time [s]'); end
    legend('meas','id-sim','Location','best');
end

%% ---------------------------- helpers ----------------------------------
function M = rigidInertia(m, L, r)
Ixx = 0.5 * m * r^2;                 % about cylinder axis (X)
Iyy = (1/12) * m * (3*r^2 + L^2);    % Y
Izz = Iyy;                           % Z
M = [ Ixx  0    0    0  0  0;
        0  Iyy  0    0  0  0;
        0   0  Izz   0  0  0;
        0   0   0    m  0  0;
        0   0   0    0  m  0;
        0   0   0    0  0  m ];
end
