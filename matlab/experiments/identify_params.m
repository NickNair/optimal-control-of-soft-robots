function results = identify_params(t_meas, X_meas, U_meas)
% Nonlinear system ID for Soft-Rigid model using fmincon
% Estimates: [E, d, mrigid, Lrigid, r_rigid]
% Inputs:
%   t_meas : [N x 1] time vector
%   X_meas : [N x nx] measured states (nx = 2*ndof recommended)
%   U_meas : [N x nu] controls (nu must match what dynamicsSoftFuruta expects)
%
% Requires the SoftRigid model on the path: call add_repo_paths('SoftRigid') first
% (test_synth_id.m does this).

%% ------------------------------- Setup ---------------------------------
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

% --- Initial guess (can be rough) ---
prop.E = 1e6;         % to be identified
prop.d = 1e4;         % to be identified
prop.v = 0.5;
prop.G = prop.E / (2 * (1 + prop.v));
prop.r = 0.03;
Jy = (pi/4) * prop.r^4; Jz = Jy; Jx = Jy + Jz; A = pi * prop.r^2;
prop.M_bar = 1e3 * diag([Jx, Jy, Jz, A, A, A]);
prop.Sigma  = diag([prop.G*Jx, prop.E*Jy, prop.E*Jz, A*prop.E, A*prop.G, A*prop.G]);
prop.Upsilon = prop.d * diag([Jx, 3*Jy, 3*Jz, 3*A, A, A]);
prop.K = computeK(prop);
prop.D = computeD(prop);
prop.G_bar = [0; 0; 0; 0; 0; -9.81];

prop.mrigid  = 1.0;     % to be identified
prop.Lrigid  = 0.30;    % to be identified
prop.r_rigid = 0.06;    % to be identified
prop.M_rlink = rigidInertia(prop.mrigid, prop.Lrigid, prop.r_rigid);

nx = size(X_meas,2);
tspan = t_meas(:);
x0_meas = X_meas(1,:).';

%% --------------------- Parameter vector & bounds -----------------------
theta0 = [ prop.E, prop.d, prop.mrigid, prop.Lrigid, prop.r_rigid ]';
lb =     [ 1e4,    1e2,    0.05,       0.05,        0.005 ]';
ub =     [ 5e8,    1e7,    50.0,       1.00,        0.20  ]';

scale = theta0;
to_internal   = @(th) th ./ scale;
from_internal = @(z)  z  .* scale;

z0  = to_internal(theta0);
zlb = to_internal(lb);
zub = to_internal(ub);

%% -------------------------- Simulation bits ----------------------------
u_of_t = @(t) interp1(tspan, U_meas, t, 'linear', 'extrap');

if nx == 2*prop.ndof
    W = diag([10*ones(prop.ndof,1); 1*ones(prop.ndof,1)]);
else
    W = eye(nx);
end

odeopt = odeset('RelTol',1e-3,'AbsTol',1e-6,'MaxStep',max(1e-2,mean(diff(tspan))));

%% ------------------------------ Objective ------------------------------
    function [J, sim] = objective_wrap(z)
        theta = from_internal(z);
        prop_i = update_prop(prop, theta);
        dyn = @(t,x) dynamicsSoftFuruta(x, u_of_t(t), prop_i);

        x0 = x0_meas;
        if numel(x0) ~= size(X_meas,2)
            if numel(x0)==prop.ndof, x0=[x0; zeros(prop.ndof,1)]; else, error('x0 dim'); end
        end

        [t_sim, x_sim] = ode45(dyn, tspan, x0, odeopt);
        Xsim = x_sim;
        if size(Xsim,2) ~= size(X_meas,2), Xsim = Xsim(:,1:size(X_meas,2)); end

        Etraj = Xsim - X_meas;

        J = 0.0;
        for k = 1:size(Etraj,1)
            ek = Etraj(k,:).';
            J  = J + ek.'*W*ek;
        end
        J = J + 1e-8 * sum((z - z0).^2); % tiny Tikhonov

        if nargout>1
            sim.t = t_sim; sim.X = Xsim;
            sim.theta = theta; sim.prop = prop_i;
        end
    end

%% ------------------------------ Optimize -------------------------------
opts = optimoptions('fmincon', ...
    'Algorithm','interior-point', ...
    'Display','iter-detailed', ...
    'MaxFunctionEvaluations', 5e4, ...
    'MaxIterations', 500, ...
    'StepTolerance', 1e-12, ...
    'OptimalityTolerance', 1e-6, ...
    'ConstraintTolerance', 1e-9, ...
    'ScaleProblem','obj-and-constr');

[z_hat, Jbest, exitflag, output] = fmincon(@(z) objective_wrap(z), z0, ...
    [],[],[],[], zlb, zub, [], opts);

[~, sim_best] = objective_wrap(z_hat);
theta_hat = from_internal(z_hat);

names = ["E","d","mrigid","Lrigid","r_rigid"];
T = table(names.', theta0, theta_hat, lb, ub, ...
    'VariableNames', {'param','initial','estimate','lower','upper'});

disp('=== Identification results ==='); disp(T);
disp('Final cost:'), disp(Jbest); disp('Exitflag:'), disp(exitflag); disp(output);

results.theta0    = theta0;
results.theta_hat = theta_hat;
results.table     = T;
results.sim       = sim_best;

end

%% ---------------------------- helpers ----------------------------------
function prop_o = update_prop(prop_i, theta)
E         = theta(1);
d         = theta(2);
mrigid    = theta(3);
Lrigid    = theta(4);
r_rigid   = theta(5);

prop_o = prop_i;
prop_o.E = E;
prop_o.d = d;
prop_o.G = E / (2 * (1 + prop_o.v));

r = prop_o.r;
Jy = (pi/4) * r^4; Jz = Jy; Jx = Jy + Jz; A = pi * r^2;

prop_o.M_bar  = 1e3 * diag([Jx, Jy, Jz, A, A, A]);
prop_o.Sigma  = diag([prop_o.G*Jx, prop_o.E*Jy, prop_o.E*Jz, A*prop_o.E, A*prop_o.G, A*prop_o.G]);
prop_o.Upsilon = prop_o.d * diag([Jx, 3*Jy, 3*Jz, 3*A, A, A]);

prop_o.K = computeK(prop_o);
prop_o.D = computeD(prop_o);

prop_o.mrigid  = mrigid;
prop_o.Lrigid  = Lrigid;
prop_o.r_rigid = r_rigid;
prop_o.M_rlink = rigidInertia(mrigid, Lrigid, r_rigid);
end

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
