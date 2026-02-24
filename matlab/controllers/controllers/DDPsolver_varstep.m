
function [X,U,ddp] = DDPsolver_varstep(fd, derivatives, cost, ddp)

Nx = ddp.Nx;
Nu = ddp.Nu;
N  = ddp.N;
U = ddp.U0;
dt = ddp.dt;

X = zeros(N+1,Nx);
X(1,:) = ddp.x0';

fprintf('[DDP]: Computing state trajectory with ODE45 from initial U0 \n');
for i = 1:N
    u_i = U(i,:)';
    x_i = X(i,:)';
    ode_fun = @(t, x) fd(x, u_i);
    [~, x_out] = ode45(ode_fun, [0 dt], x_i);
    X(i+1,:) = x_out(end, :);
end

prev_cost = 0;
for i = 1:N
    prev_cost = prev_cost + cost.runningCost(X(i,:)', U(i,:)', i);
end
prev_cost = prev_cost + cost.terminalCost(X(end,:)');

ddp.deriv_time = 0;
fprintf('[DDP]: Start iLQR algorithm \n');
start_time = tic;

for itr = 1:ddp.max_iters
    fprintf('[DDP]: iter = %d \n', itr);
    mu = ddp.mu;
    bp = 0;

    while bp == 0
        [Vx, Vxx] = cost.terminalDerivatives(X(N+1,:)');
        dV = [0 0];

        for i = N:-1:1
            [lx, lu, lxx, luu, lux] = cost.runningDerivatives(X(i,:)', U(i,:)', i);

            tic;
            [fx, fu] = derivatives(X(i,:)', U(i,:)' );
            ddp.deriv_time = ddp.deriv_time + toc;

            Qx = lx + fx' * Vx;
            Qu = lu + fu' * Vx;
            Qxx = lxx + fx' * Vxx * fx;
            Quu = luu + fu' * Vxx * fu;
            Qux = lux + fu' * Vxx * fx;

            Quu_reg = Quu + mu * eye(Nu);
            Qux_reg = Qux;

            [~, d] = chol(Quu_reg);
            if d ~= 0
                mu = 10 * mu;
                break;
            end

            l_k = Quu_reg \ Qu;
            K_k = Quu_reg \ Qux_reg;

            Vx = Qx - K_k' * Qu - Qux' * l_k + K_k' * Quu * l_k;
            Vxx = Qxx - K_k' * Qux - Qux' * K_k + K_k' * Quu * K_k;
            dV = dV + [-l_k' * Qu, 0.5 * l_k' * Quu * l_k];

            l{i} = l_k;
            K{i} = K_k;
        end

        if d == 0
            bp = 1;
        end
    end

    fprintf('[DDP]: End of Backward Pass \n');
    fprintf('[DDP]: Starting Forward Pass with ODE45 \n');

    X_star = zeros(N+1, Nx);
    U_star = zeros(N, Nu);
    X_star(1,:) = X(1,:);

    for alpha = ddp.alphas
        diverge = false;
        for i = 1:N
            error = X_star(i,:)' - X(i,:)';
            u_star = U(i,:)' - K{i} * error - alpha * l{i};
            U_star(i,:) = u_star;

            ode_fun = @(t, x) fd(x, u_star);
            [~, x_out] = ode45(ode_fun, [0 dt], X_star(i,:)');
            x_next = x_out(end, :);
            if any(abs(x_next) > 1e8)
                diverge = true;
                break;
            end
            X_star(i+1,:) = x_next;
        end
        if diverge
            continue;
        end

        total_cost = 0;
        for i = 1:N
            total_cost = total_cost + cost.runningCost(X_star(i,:)', U_star(i,:)', i);
        end
        total_cost = total_cost + cost.terminalCost(X_star(end,:)');

        dcost = total_cost - prev_cost;
        expected = alpha * dV(1) + alpha^2 * dV(2);
        if expected < 0
            z = dcost / expected;
        else
            z = sign(dcost);
        end

        if z > ddp.zMin
            fprintf('[DDP]: End of Forward Pass, step size = %.4f | cost = %.6f\n', alpha, total_cost);
            break;
        end
    end

    fprintf('[DDP]: x(N): '); disp(X_star(end,:));
    total_costs(itr) = total_cost;

    if total_cost < prev_cost
        X = X_star;
        U = U_star;
    end

    if abs(prev_cost - total_cost) < ddp.tolerence
        break;
    end
    prev_cost = total_cost;
end

ddp.endtime = toc(start_time);
fprintf('[DDP]: End of Algorithm\n');
fprintf('[DDP]: Total Run Time: %.6f s\n', ddp.endtime);
fprintf('[DDP]: Time computing gradients: %.6f s\n', ddp.deriv_time);

ddp.X_ref = X;
ddp.U_ref = U;
ddp.K = K;
ddp.l = l;
ddp.total_costs = total_costs;
end