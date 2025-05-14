
function [X, U, ddp] = IDDPsolver(f_implicit, deriv_implicit, cost, ddp)
% IDDPsolver - Implicit DDP solver using implicit dynamics constraints
% f_implicit(x, u, y): residual of implicit dynamics: should be 0 at solution
% deriv_implicit(x, u, y): returns Fx, Fu, Fy = Jacobians of f_implicit w.r.t. x, u, y

Nx = ddp.Nx;
Nu = ddp.Nu;
N  = ddp.N;
U = ddp.U0;
X = zeros(N+1, Nx);
X(1,:) = ddp.x0';

% Initial guess (crude)
for k = 1:N
    X(k+1,:) = X(k,:) + ddp.dt * f_implicit(X(k,:)', U(k,:)', X(k,:)')';
end

prev_cost = 0;
for k = 1:N
    prev_cost = prev_cost + cost.runningCost(X(k,:)', U(k,:)', k);
end
prev_cost = prev_cost + cost.terminalCost(X(end,:)');

fprintf('[IDDP] Starting optimization\n');
start_time = tic;

for itr = 1:ddp.max_iters
    fprintf('[IDDP] Iteration %d\n', itr);
    for k = 1:N
        lambda{k} = zeros(Nx,1);  % dual for dynamics constraint
    end

    [Vx, Vxx] = cost.terminalDerivatives(X(N+1,:)');
    dV = [0 0];

    for k = N:-1:1
        xk = X(k,:)'; uk = U(k,:)'; yk = X(k+1,:)';
        [lx, lu, lxx, luu, lux] = cost.runningDerivatives(xk, uk, k);
        [Fx, Fu, Fy] = deriv_implicit(xk, uk, yk);
        fk = f_implicit(xk, uk, yk);

        Vx_bar = Vx + Vxx * fk;

        Qx = lx + Fx' * Vx_bar;
        Qu = lu + Fu' * Vx_bar;
        Qxx = lxx + Fx' * Vxx * Fx;
        Quu = luu + Fu' * Vxx * Fu;
        Qux = lux + Fu' * Vxx * Fx;

        Quu_reg = Quu + ddp.mu * eye(Nu);
        [~, d] = chol(Quu_reg);
        if d ~= 0
            ddp.mu = 10 * ddp.mu;
            continue;
        end

        l_k = -Quu_reg \ Qu;
        K_k = -Quu_reg \ Qux;

        l{k} = l_k;
        K{k} = K_k;

        Vx = Qx + K_k' * Quu * l_k + K_k' * Qu + Qux' * l_k;
        Vxx = Qxx + K_k' * Quu * K_k + K_k' * Qux + Qux' * K_k;
        dV = dV + [-l_k' * Qu, 0.5 * l_k' * Quu * l_k];
    end

    % Forward Pass with Newton solve for implicit dynamics
    success = false;
    for alpha = ddp.alphas
        X_new = zeros(N+1, Nx);
        U_new = zeros(N, Nu);
        X_new(1,:) = X(1,:);

        for k = 1:N
            dx = X_new(k,:)' - X(k,:)';
            du = alpha * l{k} + K{k} * dx;
            U_new(k,:) = U(k,:)' + du;

            y = X(k+1,:)';
            for it=1:5
                fval = f_implicit(X_new(k,:)', U_new(k,:)', y);
                [~, ~, Fy] = deriv_implicit(X_new(k,:)', U_new(k,:)', y);
                dy = -Fy \ fval;
                y = y + dy;
                if norm(dy) < 1e-8
                    break;
                end
            end
            X_new(k+1,:) = y';
        end

        cost_new = 0;
        for k = 1:N
            cost_new = cost_new + cost.runningCost(X_new(k,:)', U_new(k,:)', k);
        end
        cost_new = cost_new + cost.terminalCost(X_new(end,:)');

        dcost = cost_new - prev_cost;
        expected = alpha * dV(1) + alpha^2 * dV(2);
        if expected < 0
            z = dcost / expected;
        else
            z = sign(dcost);
        end

        if z > ddp.zMin
            fprintf('[IDDP] Step accepted: alpha = %.2f | cost = %.6f\n', alpha, cost_new);
            X = X_new;
            U = U_new;
            prev_cost = cost_new;
            success = true;
            break;
        end
    end

    if ~success
        fprintf('[IDDP] No step accepted\n');
        break;
    end
end

ddp.X_ref = X;
ddp.U_ref = U;
ddp.K = K;
ddp.l = l;
ddp.endtime = toc(start_time);
fprintf('[IDDP] Done in %.2fs\n', ddp.endtime);
end