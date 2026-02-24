h = 0.01;
B_Z1 = rand(6,10);
B_Z2 = rand(6,10);
q = rand(10,1);
qd = rand(10,1);
qdd = rand(10,1);
xi_star = rand(6,1);
[Omega,Z,g_h,T,S_here,Sd_here,f,fd,adjOmegap,dSdq_qd,dSdq_qdd,dSddq_qd] = ComputeForwardPassTerms_mex(h, B_Z1, B_Z2, q, qd, qdd, xi_star);
disp(dSddq_qd);
[Omega,Z,g_h,T,S_here,Sd_here,f,fd,adjOmegap,dSdq_qd,dSdq_qdd,dSddq_qd] = ComputeForwardPassTerms(h, B_Z1, B_Z2, q, qd, qdd, xi_star);
disp(dSddq_qd);

% Load test inputs
% load('test_compute_dSTdqFC_inputs.mat');
% F_C = rand(6,1);
% % Run original MATLAB version
% dSTdq_matlab = compute_dSTdqFC(h, Omega, B_Z1, B_Z2, Z, T, f, fd, adjOmegap, F_C);
% 
% % Run C++ MEX version
% dSTdq_mex = compute_dSTdqFC_mex(h, Omega, B_Z1, B_Z2, Z, T, f, fd, adjOmegap, F_C);
% 
% % Compare results
% diff_norm = norm(dSTdq_matlab - dSTdq_mex);
% disp(['Difference norm: ', num2str(diff_norm)]);
% 
% if diff_norm < 1e-10
%     disp('✅ MEX and MATLAB outputs match!');
% else
%     disp('❌ Mismatch! Investigate further.');
% end
