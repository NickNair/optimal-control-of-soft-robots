
function [X, U, ddp] = MS_DDPsolver(fd, derivatives, cost, ddp)

Nx = ddp.Nx; Nu = ddp.Nu; N = ddp.N;
U = ddp.U0;
X = zeros(N+1,Nx);
X(1,:) = ddp.x0';
for i = 1:N
    X(i+1,:) = fd(X(i,:)', U(i,:)');
end

mu_merit = ddp.mu_merit;
p_norm = 2;
rho = 0.5; 
gamma = 0.2;

prev_cost = 0;
for k = 1:N
    prev_cost = prev_cost + cost.runningCost(X(k,:)', U(k,:)', k);
end
prev_cost = prev_cost + cost.terminalCost(X(end,:)');

start_time = tic;
for itr = 1:ddp.max_iters
    fprintf('[MS-DDP]: Iteration %d\n', itr);

    for i = 1:N
        defects{i} = fd(X(i,:)', U(i,:)') - X(i+1,:)';
    end

    [Vx, Vxx] = cost.terminalDerivatives(X(end,:)');
    dV = [0 0];

    for k = N:-1:1
        [lx, lu, lxx, luu, lux] = cost.runningDerivatives(X(k,:)', U(k,:)', k);
        [fx, fu] = derivatives(X(k,:)', U(k,:)');

        d_k = defects{k};
        Vx_bar = Vx + Vxx * d_k;

        Qx = lx + fx' * Vx_bar;
        Qu = lu + fu' * Vx_bar;
        Qxx = lxx + fx' * Vxx * fx;
        Quu = luu + fu' * Vxx * fu;
        Qux = lux + fu' * Vxx * fx;

        Quu_reg = Quu + ddp.mu * eye(Nu);
        [~, d] = chol(Quu_reg);
        if d ~= 0
            ddp.mu = 10 * ddp.mu;
            continue;
        end

        l_k = -Quu_reg \ Qu;
        K_k = -Quu_reg \ Qux;

        l{k} = l_k; K{k} = K_k;

        Vx = Qx + K_k' * Quu * l_k + K_k' * Qu + Qux' * l_k;
        Vxx = Qxx + K_k' * Quu * K_k + K_k' * Qux + Qux' * K_k;

        dV = dV + [-l_k' * Qu, 0.5 * l_k' * Quu * l_k];
    end

    % Forward rollout and Armijo-style merit-based step acceptance
    X_star = zeros(N+1,Nx); X_star(1,:) = X(1,:);
    U_star = zeros(N,Nu);
    total_defect = 0;
    diverge =false;
    for alpha = ddp.alphas
        for k = 1:N
            dx = X_star(k,:)' - X(k,:)';
            du = alpha * l{k} + K{k} * dx;
            U_star(k,:) = U(k,:)' + du;
            X_star(k+1,:) = (fd(X_star(k,:)', U_star(k,:)') + (1 - alpha) * defects{k})';
            if any(abs(X_star(k+1,:)) > 1e8)
                diverge = true;
                break;
            end
        end
        if diverge
            continue;
        end


        cost_star = 0;
        for k = 1:N
            cost_star = cost_star + cost.runningCost(X_star(k,:)', U_star(k,:)', k);
        end
        cost_star = cost_star + cost.terminalCost(X_star(end,:)');

        dcost = cost_star - prev_cost;
        expected_cost = alpha * dV(1) + 0.5 * alpha^2 * dV(2);

        defect_norm = 0;
        for k = 1:N
            d_k = fd(X_star(k,:)', U_star(k,:)') - X_star(k+1,:)';
            defect_norm = defect_norm + norm(d_k, p_norm)^p_norm;
        end
        defect_norm = defect_norm^(1/p_norm);

        EC = expected_cost;
        merit_old = prev_cost + mu_merit * defect_norm;
        merit_new = cost_star + mu_merit * defect_norm;

        if defect_norm > ddp.kappa_d
            mu_merit = EC / ((1 - rho) * defect_norm) + ddp.mu0;
        end

        if merit_new < merit_old + gamma * (EC - alpha * mu_merit * defect_norm)
            fprintf('[MS-DDP]: Accepted alpha = %.2f | cost = %.6f | merit = %.6f\n', ...
                alpha, cost_star, merit_new);
            X = X_star;
            U = U_star;
            prev_cost = cost_star;
            break;
        end
    end

    fprintf('[MS-DDP]: x(N) = '); disp(X(end,:));
    total_costs(itr) = prev_cost;

    if itr > 1 && abs(total_costs(itr) - total_costs(itr-1)) < ddp.tolerence
        break;
    end
end

ddp.X_ref = X;
ddp.U_ref = U;
ddp.l = l;
ddp.K = K;
ddp.total_costs = total_costs;
ddp.endtime = toc(start_time);
fprintf('[MS-DDP]: Done in %.2fs\n', ddp.endtime);
end