%% Export dG_dq samples for SIP (for Python parity checks)
clear; clc; close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('SIP');

prop.analytical = 1;
prop.L = 1;
prop.B = @(X) [0 0; 1 X; zeros(4, 2)];
prop.ndof = 2;
prop.np = 10;
prop.h = 0.01;
prop.xi_star = [0;0;0;1;0;0];
prop.g_X_init = eye(4);
prop.g_X_init(:,1) = [0; 0; 1; 0];
prop.g_X_init(:,3) = [-1; 0; 0; 0];
prop.r = 0.05;
Jy = (pi/4)*prop.r^4;
Jz = Jy; Jx = Jy + Jz;
A = pi*prop.r^2;
prop.G_bar = [0; 0; 0; 0; 0; -9.81];

m_vals = [1 3 5 7 9];
q = zeros(prop.ndof, 1);

samples = struct();
samples.m_vals = m_vals;
samples.dGdq = zeros(prop.ndof, prop.ndof, numel(m_vals));

for i = 1:numel(m_vals)
    m = m_vals(i);
    prop.mass_density = m / (pi * prop.r^2 * prop.L);
    prop.M_bar = prop.mass_density * diag([Jx, Jy, Jz, A, A, A]);
    samples.dGdq(:,:,i) = dG_dq(q, prop);
end

save(data_path(fullfile('mat','dG_dq_samples.mat')), 'samples');
fprintf('Saved dG_dq samples to %s\n', data_path(fullfile('mat','dG_dq_samples.mat')));
