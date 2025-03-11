function [X,U,Quus,Qus,Quxs,ddp]=ddpSolve(U0,x0,fd,derivatives,J,ddp,prop)

Nx = ddp.Nx;
Nu = ddp.Nu;
N  = ddp.N;
U = U0; 

X = zeros(N+1,Nx);
X(1,:) = x0';

for i=1:N
    X(i+1,:)= fd(X(i,:)',U(i,:)',prop);
end

prev_cost = J(X,U,ddp);

ddp.deriv_time = 0;
start_time = tic ;
% Start the algorithm
for itr=1:ddp.max_iters
    itr
    % Backward Pass
    Vx = ddp.W{N+1}*(X(N+1,:)' - ddp.x_goal);
    Vxx = ddp.W{N+1};

    % Qus = zeros(N,Nu);
    % Quus = zeros(N,Nu,Nu);
    % Quxs = zeros(N,Nu,Nx);
    
    for i=N:-1:1
        W = ddp.W{i};
        R = ddp.R{i};

        gx = W*(X(i,:)' - ddp.x_goal);
        gu = R*U(i,:)';
        gxx = W;
        gux = 0;
        guu = R;

        tic
        [fx,fu] = derivatives(X(i,:)',U(i,:)',prop);
        ddp.deriv_time =  ddp.deriv_time + toc;
        Qx = gx + fx' * Vx;
        Qu = gu + fu' * Vx;
        Qxx = gxx + fx' * Vxx * fx;
        Quu = guu + fu' * Vxx * fu;
        Qux = gux + fu' * Vxx * fx;

        Qus{i} = Qu;
        Quus{i} = Quu;
        Quxs{i} = Qux;

        Quu_inv = inv(Quu);
        Vx = Qx - Qux' * Quu_inv * Qu;
        Vxx = Qxx - Qux' * Quu_inv * Qux;
    end
    
    
    X_star = zeros(N+1,Nx);
    U_star = zeros(N,Nu);

    X_star(1,:) = X(1,:);
    for i=1:N
        i
        error = X_star(i,:)' - X(i,:)';
        Qus{i}
        Quus{i}
        Quxs{i}
        X_star(i,:)
        U_star(i,:)
        U_star(i,:) = U(i,:)' - inv(Quus{i})*(Qus{i} + Quxs{i}*error);
        X_star(i+1,:) = (fd(X_star(i,:)',U_star(i,:)',prop))';
    end
    
    X_star(end,:)
    
    total_cost= J(X_star,U_star,ddp);
    total_costs(itr)= total_cost;
    

    if total_cost < prev_cost
        X = X_star;
        U = U_star;
    end
    abs(prev_cost - total_cost) ;
    if abs(prev_cost - total_cost) < ddp.tolerence

        break;
    end

    prev_cost = total_cost;

end
ddp.endtime = toc(start_time);
ddp.X_ref = X;
ddp.U_ref = U;
ddp.Quus  = Quus;
ddp.Quxs  = Quxs;
ddp.Qus   = Qus;

end
