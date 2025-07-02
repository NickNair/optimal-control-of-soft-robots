function [X,U,ddp] = DDPsolver(fd, derivatives, cost, ddp)

Nx = ddp.Nx;
Nu = ddp.Nu;
N  = ddp.N;
U  = ddp.U0;
X = zeros(N+1,Nx);
X(1,:) = ddp.x0';

fprintf('[DDP]: Computing state trajectory from initial U0 \n');
for i = 1:N
    X(i+1,:) = fd(X(i,:)', U(i,:)');
    if any(abs(X(i+1,:)) > 1e8)
        ddp.success=0;
        
        return
    end
end

prev_cost = 0;
for i = 1:N
    prev_cost = prev_cost + cost.runningCost(X(i,:)', U(i,:)', i);
end
prev_cost = prev_cost + cost.terminalCost(X(end,:)');

ddp.deriv_time = 0;
fprintf('[DDP]: Start iLQR algorithm \n');
% start_time = tic;

for itr = 1:ddp.max_iters
    fprintf('[DDP]: iter = %d \n', itr);

    % === Backward Pass ===
    fprintf('[DDP]: Starting Backward Pass \n');
    mu = ddp.mu;
    bp = 0;

    while bp == 0
        [Vx, Vxx] = cost.terminalDerivatives(X(N+1,:)');
        dV = [0 0];

        for i = N:-1:1
            [lx, lu, lxx, luu, lux] = cost.runningDerivatives(X(i,:)', U(i,:)', i);

            % tic;
            [fx, fu] = derivatives(X(i,:)', U(i,:)' );
            % ddp.deriv_time = ddp.deriv_time + toc;

            Qx = lx + fx' * Vx;
            Qu = lu + fu' * Vx;
            Qxx = lxx + fx' * Vxx * fx;
            Quu = luu + fu' * Vxx * fu;
            Qux = lux + fu' * Vxx * fx;

            % === DDP-style second-order corrections ===
            if isfield(ddp, 'use_ddp') && ddp.use_ddp

                eps = 1e-5;

                % Init Hessians
                fxx = zeros(Nx, Nx, Nx);
                fxu = zeros(Nx, Nx, Nu);
                fuu = zeros(Nx, Nu, Nu);
    
                % Storing Canonical Base
                x_bases = eye(Nx);
                u_bases = eye(Nu);
    
                % Differentiation w.r.t. x
                for j = 1:Nx
                    % Perturbating x
                    x_tilde1 = X(i,:)' - eps*x_bases(:, j);
                    x_tilde2 =  X(i,:)' + eps*x_bases(:, j);
    
                    % Compute Analytical Derivatives
                    [fx1, ~] = derivatives(x_tilde1, U(i,:)');
                    [fx2, ~] = derivatives(x_tilde2 , U(i,:)');
    
                    % Finite Difference
                    fxx(:, :, j) = 0.5*(fx2 - fx1)/eps;
                end
    
                % Differentiation w.r.t. u
                for j = 1:Nu
                    % Perturbating x
                    u_tilde1 = U(i,:)' - eps*u_bases(:, j);
                    u_tilde2 = U(i,:)' + eps*u_bases(:, j);
    
                    % Compute Analytical Derivatives
                    [fx1, fu1] = derivatives(X(i,:)', u_tilde1);
                    [fx2, fu2] = derivatives(X(i,:)', u_tilde2);
    
                    % Finite Difference
                    fxu(:, :, j) = 0.5*(fx2 - fx1)/eps;
                    fuu(:, :, j) = 0.5*(fu2 - fu1)/eps;
                end
    
                    %% Symmetrize
                    fxx = 0.5*(fxx + permute(fxx, [1 3 2]));
                    fuu = 0.5*(fuu + permute(fuu, [1 3 2]));


                    Qxx_extra = zeros(Nx, Nx);
                    for k = 1:Nx
                        Qxx_extra = Qxx_extra + Vx(k) * squeeze(fxx(k,:,:));
                    end
                    Qxx = Qxx + Qxx_extra;

                    Qux_extra = zeros(Nu, Nx);
                    Quu_extra = zeros(Nu, Nu);
                    for k = 1:Nx
                        Qux_extra = Qux_extra + Vx(k) * squeeze(fxu(k,:,:));
                        Quu_extra = Quu_extra + Vx(k) * squeeze(fuu(k,:,:));
                    end
                    Qux = Qux + Qux_extra;
                    Quu = Quu + Quu_extra;

                    
            end

            % Regularization
            Quu_reg = Quu + mu * eye(Nu);
            Qux_reg = Qux;

            [~, d] = chol(Quu_reg);
            if d ~= 0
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

        if d ~= 0
            bp = 0;
            mu = 10 * mu;
        else
            bp = 1;
        end
    end

    % === Forward Pass ===
    fprintf('[DDP]: End of Backward Pass \n');
    fprintf('[DDP]: Starting Forward Pass \n');

    X_star = zeros(N+1, Nx);
    U_star = zeros(N, Nu);
    X_star(1,:) = X(1,:);

    for alpha = ddp.alphas
        diverge = false;
        for i = 1:N
            error = X_star(i,:)' - X(i,:)';
            U_star(i,:) = U(i,:)' - K{i} * error - alpha * l{i};
            X_star(i+1,:) = (fd(X_star(i,:)', U_star(i,:)'))';
            if any(abs(X_star(i+1,:)) > 1e8)
                diverge = true;
                break;
            end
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
        expected = alpha * (dV(1) + alpha * dV(2));

        if expected < 0
            z = dcost / expected;
        else
            z = sign(dcost);
            warning('Non-positive expected reduction');
        end

        if z > ddp.zMin
            fprintf('[DDP]: End of Forward Pass, step size = %f\n', alpha);
            break;
        end
    end

    fprintf('[DDP]: x(N): ');
    disp(X_star(end,:));

    total_costs(itr) = total_cost;

    if total_cost < prev_cost
        X = X_star;
        U = U_star;
    end

    % if (X(end,1)<=0.1e-3)
    %     break
    % end
    if abs(prev_cost - total_cost) < ddp.tolerence
        break;
    end

    if norm(X_star(end,1:2)') < 1e-3
        break;
    end
    prev_cost = total_cost;
end

% ddp.endtime = toc(start_time);
fprintf('[DDP]: End of Algorithm\n');
ddp.success =1;
% fprintf('[DDP]: Total Run Time: %f\n', ddp.endtime);
% fprintf('[DDP]: Time computing gradients: %f\n', ddp.deriv_time);

ddp.X_ref = X;
ddp.U_ref = U;
ddp.K = K;
ddp.l = l;
ddp.total_costs = total_costs;
end
