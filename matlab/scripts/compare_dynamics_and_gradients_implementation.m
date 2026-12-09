%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Script to Test Dynamics + Gradients for GVS %
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('RSIP');


%% ----------------------
%  GVS Model Properties
% -----------------------
prop.analytical = 0;
prop.dt = 0.01;
prop.L = 1;  % Total length
prop.B_soft = @(X) [0 0; 
                    1 X
                    0 0 ;
                    zeros(3,2)];  
prop.B_joint = [0 1 0 0 0 0]';
prop.ndof = 3;
prop.h = 0.01;  % Spatial discretization
prop.xi_star_soft = [0; 0; 0; 1; 0; 0];
prop.xistar_joint = [0; 0; 0; 0; 0; 0];
prop.g_X_init = eye(4);
prop.g_X_init(:,1) = [0; 0; 1; 0];
prop.g_X_init(:,3) = [-1; 0; 0; 0];

% Material properties
prop.E = 1e6;  
prop.v = 0.5;  
prop.G = prop.E / (2 * (1 + prop.v));  
prop.r = 0.03;
Jy = (pi/4) * prop.r^4;
Jz = Jy;
Jx = Jy + Jz;
A  = pi * prop.r^2;
prop.M_bar   = 1e3 * diag([Jx, Jy, Jz, A, A, A]);
prop.Sigma   = diag([prop.G*Jx, prop.E*Jy, prop.E*Jz, A*prop.E, A*prop.G, A*prop.G]);
prop.Upsilon = 1e4 * diag([Jx, 3*Jy, 3*Jz, 3*A, A, A]);
prop.K       = computeK(prop);
prop.D       = computeD(prop);
prop.G_bar   = [0; 0; 0; 0; 0; -9.81];

% ----------------------
% Deterministic Test Cases (matching DAE script)
% ----------------------
testCases = {
    {zeros(prop.ndof,1),              zeros(prop.ndof,1),               zeros(prop.ndof,1),               0}
    {ones(prop.ndof,1)*0.1,           ones(prop.ndof,1)*0.05,           zeros(prop.ndof,1),               0.2}
    {linspace(0,0.5,prop.ndof)',      linspace(0.1,0.2,prop.ndof)',     linspace(-0.05,0.05,prop.ndof)',  0.1}
    {[0.2; -0.1; 0.05],               [0.1; 0.05; -0.05],               [0.02; -0.01; 0.0],               0.05}
    {[0; 0.1; -0.1],                  [0.05; -0.05; 0.1],               zeros(prop.ndof,1),               0.3}
    {[0.3; -0.2; 0.1],                [-0.1; 0.2; -0.05],               [0.05; 0; -0.02],                  -0.1}
};

results = struct();

for i = 1:length(testCases)
    [q, qd, qdd, u] = testCases{i}{:};
    
    % --- Compute dynamics ---
    ID = dynamicsRSIP([q; qd], u, prop);

    % --- Compute selected gradients ---
    [dID_dq, dID_dqd, dID_dqdd, dtau_dq, dtau_dqd, dtau_du] = ...
        TEST_dynamicsGradientRSIP(q, qd, ID(prop.ndof+1:end), u, prop);

    % Store results
    results(i).q        = q;
    results(i).qd       = qd;
    results(i).qdd      = qdd;
    results(i).u        = u;
    results(i).ID       = ID;
    results(i).dID_dq   = dID_dq;
    results(i).dID_dqd  = dID_dqd;
    results(i).dID_dqdd = dID_dqdd;
    results(i).dtau_dq  = dtau_dq;
    results(i).dtau_dqd = dtau_dqd;
    results(i).dtau_du  = dtau_du;
end

%% ----------------------
% Display summary
% ----------------------
for i = 1:length(results)
    fprintf('\n=== Test Case %d ===\n', i);
    disp('q:'); disp(results(i).q');
    disp('qd:'); disp(results(i).qd');
    disp(['u: ', num2str(results(i).u)]);
    disp('ID:'); disp(results(i).ID);
    disp('dID_dq:'); disp(results(i).dID_dq);
    disp('dID_dqd:'); disp(results(i).dID_dqd);
    disp('dID_dqdd:'); disp(results(i).dID_dqdd);
    disp('dtau_du:'); disp(results(i).dtau_du);
end

%% Save for C++ comparison
save(data_path(fullfile('mat','gvs_testcases.mat')), 'results', 'prop');
