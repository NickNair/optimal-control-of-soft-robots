function [q_sol, err_hist] = InverseKinematicsSolver(q0, p_targets, target_indices, prop, max_iters, tol)
% InverseKinematicsGVS - Gauss-Newton inverse kinematics solver for GVS soft robots
%
% Inputs:
%   q0         - Initial guess of configuration (ndof x 1)
%   p_targets  - (N x 3) target positions along the robot
%   prop       - Robot properties (must include B_joint, B_soft, etc.)
%   max_iters  - Maximum number of iterations
%   tol        - Convergence tolerance on residual norm
%
% Outputs:
%   q_sol      - Final solved configuration (ndof x 1)
%   err_hist   - Error norm at each iteration

    q = q0;
    ndof = length(q);
    N = size(p_targets, 1);
    err_hist = [];

    for iter = 1:max_iters
        % Compute residuals and Jacobian in one integration pass
        [residuals, J_stack] = computeResidualAndJacobianStacked(q, p_targets, prop, target_indices);

        % Gauss-Newton step
        alpha = 0.1; % step size (tune this)
        grad = 2 * J_stack' * residuals;
        q = q - alpha * grad;

        % Track error
        err = norm(residuals);
        err_hist(end+1) = err;

        % Convergence check
        if err < tol
            break;
        end
    end

    q_sol = q;
end

function [residuals, J_stack] = computeResidualAndJacobianStacked(q, p_targets, prop, target_indices)
    % Inputs:
    %   q              - generalized coordinates (ndof x 1)
    %   p_targets      - (N x 3) target positions
    %   prop           - robot model parameters
    %   target_indices - (N x 1) vector of Gauss point indices (values in [2, np])
    
    ndof = length(q);
    [Xs, ~, np] = GaussQuadrature(10);
    N = size(p_targets, 1);
    
    assert(length(target_indices) == N, 'Number of targets must match indices');

    J = zeros(6, ndof);
    eta = zeros(6, 1);
    g = prop.g_X_init;

    q_soft  = q;

    % xi_joint = prop.B_joint * q_joint + prop.xistar_joint;
    % xid_joint = prop.B_joint * 0;

    % [g_h, T_h, ~] = exp_map_T_map_d(xi_joint, xid_joint);
    % g = g * g_h;
    % J = Adj(ginv(g_h)) * (J + [T_h * prop.B_joint, zeros(6, ndof - 1)]);
    % eta = Adj(ginv(g_h)) * (eta + T_h * prop.B_joint * 0);

    residuals = zeros(3*N, 1);
    J_stack = zeros(3*N, ndof);
    
    current_target = 1;
    
    X = 0;  % Initial material coordinate
    h = 0.1;
    L = prop.L;
    ns = floor(L / h);  % Number of segments


    for i = 1:ns
        % h = Xs(i) - Xs(i-1);
        % X = Xs(i-1);
        

        % GVS soft integration
        prop.B = prop.B;
        prop.xi_star = prop.xi_star;
        [omega, omegad, Z_h] = Magnus(h, X, prop, q_soft, zeros(size(q_soft)));
        [g_h, T_h, ~] = exp_map_T_map_d(omega, omegad);

        J = Adj(ginv(g_h)) * (J + [T_h * Z_h]);
        g = g * g_h;

        X = X + h ;
        % eta = Adj(ginv(g_h)) * (eta + T_h * omegad);
        % Check if this Gauss point index is in target_indices
        idx_match = find(target_indices == i);
        if ~isempty(idx_match)
            p_i = g(1:3,4);
            r_i = p_i - p_targets(idx_match, :)';
        
            g_theta = g;
            g_theta(1:3,4) = zeros(3,1);
            J_spatial =  Adj(g_theta) * J; %% Not working for some reason 
            % J_spatial =  CoAdj(g) * J; %% Stragely works 

            J_pos = J_spatial(4:6,:);

            idx = 3*(idx_match-1)+1 : 3*idx_match;
            residuals(idx) = r_i;
            J_stack(idx, :) = J_pos;
        end
    end
end

