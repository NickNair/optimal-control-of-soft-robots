function [X,U,ddp]=fullDDPalgo(fd,derivatives,hessian,J,ddp,prop)

Nx = ddp.Nx; % state dim
Nu = ddp.Nu; % input dim 
N  = ddp.N;  % number of time steps
U  = ddp.U0; % initial guess for input sequence

X = zeros(N+1,Nx);
X(1,:) = ddp.x0'; % Initial state 

fprintf('[iLQR_V2]: Computing state trajectory from initial U0 \n');
% compute the initial trajectory using the guess U0
for i=1:N
    X(i+1,:)= fd(X(i,:)',U(i,:)',prop);
end

prev_cost = J(X,U,ddp);
alpha = ddp.alpha;
ddp.deriv_time = 0;
fprintf('[iLQR_V2]: Start iLQR algorithm \n');
start_time = tic ;
for itr=1:ddp.max_iters
    fprintf('[iLQR_V2]: iter = %d \n',itr);

    % Backward Pass
    fprintf('[iLQR_V2]: Starting Backward Pass \n');
    mu = ddp.mu;
bp=0;
while bp==0
    Vx = ddp.W{N+1}*(X(N+1,:)' - ddp.x_goal(N+1,:)');
    Vxx = ddp.W{N+1};
    dV  = [0 0];
    % Qus = zeros(N,Nu);
    % Quus = zeros(N,Nu,Nu);
    % Quxs = zeros(N,Nu,Nx);
    
    for i=N:-1:1
        W = ddp.W{i};
        R = ddp.R{i};

        gx = W*(X(i,:)' - ddp.x_goal(i,:)');
        gu = R*U(i,:)';
        gxx = W;
        gux = 0;
        guu = R;

        tic
        [fx,fu] = derivatives(X(i,:)',U(i,:)',prop);
         [fxx, fxu, fuu] = hessian(X(i,:)', U(i,:)', prop);
        ddp.deriv_time =  ddp.deriv_time + toc;
        
        Qx = gx + fx' * Vx;
        Qu = gu + fu' * Vx;
        Qxx = gxx + fx' * Vxx * fx;
        Quu = guu + fu' * Vxx  * fu;
        Qux = gux + fu' * Vxx * fx;

         

          

        for j = 1:Nx
            Qxx = Qxx + squeeze(fxx(:,:,j)) * Vx(j);
            Qux = Qux + squeeze(fxu(:,:,j)) * Vx(j);
            Quu = Quu + squeeze(fuu(:,:,j)) * Vx(j);
        end
        
        

        % Quu = guu + fu' * Vxx  * fu;
        % Quu_reg = guu + fu' * (Vxx + mu * eye(Nx))  * fu ;

        % Qux = gux + fu' * Vxx * fx;
        % Qux_reg = gux + fu' * (Vxx + mu * eye(Nx))  * fx;

        % inv_Quu_reg = inv(Quu_reg);
        [~,d] = chol(Quu);
        if d ~=0
            break
        end

        
        l_k = Quu\Qu;
        K_k = Quu\Qux;

        Vx = Qx - K_k' * Qu - Qux' * l_k + K_k' * Quu * l_k;
        Vxx = Qxx - K_k' * Qux - Qux' *K_k + K_k' * Quu * K_k;
        dV  = dV + [-l_k' * Qu  .5 * l_k' * Quu * l_k];

        l{i} = l_k;
        K{i} = K_k;
    end
    if d ~=0
       bp = 0;
       mu = 10*mu
    else
      bp =1 ;
    end

end

    
  
    
    % forward pass
    fprintf('[iLQR_V2]: End of Backward Pass \n');
    fprintf('[iLQR_V2]: Starting Forward Pass \n');
    
    X_star = zeros(N+1,Nx);
    U_star = zeros(N,Nu);

    X_star(1,:) = X(1,:);

    % TODO : Can be optimized with vectrized implementation
    for alpha = ddp.alphas
        diverge = false;

        for i=1:N
            error = X_star(i,:)' - X(i,:)' ;
            U_star(i,:) = U(i,:)' - K{i}* error - alpha * l{i};
            X_star(i+1,:) = (fd(X_star(i,:)',U_star(i,:)',prop))';
            if  any( abs(X_star(i+1,:)) > 1e8 )
                diverge = true;
                break;
            end
        end
        if diverge==true
            continue;
        end
        total_cost  = J(X_star,U_star,ddp);
        dcost = total_cost - prev_cost;
        expected =  alpha*(dV(1) + alpha*dV(2));
        if expected <0
            z = dcost/expected;
        else
            z = sign(dcost);
            warning('non-positive expected reduction: should not occur');
        end
        if (z > ddp.zMin)
            fprintf('[iLQR_V2]: End of  Forward Pass step size = %f \n',alpha);
            break;
        end

    end
    
   
    
    fprintf('[iLQR_V2]: x(N) :');
    disp(X_star(end,:));
    
    % total_cost= J(X_star,U_star,ddp);
    total_costs(itr)= total_cost;
    

    if total_cost < prev_cost
        X = X_star;
        U = U_star;
    end
    abs(prev_cost - total_cost) 
    if abs(prev_cost - total_cost) < ddp.tolerence

        break;
    end

    prev_cost = total_cost;

end
ddp.endtime = toc(start_time);
fprintf('[iLQR_V2]: End of Algorithm \n');
fprintf('[iLQR_V2]: Total Run Time : %f \n',ddp.endtime);
fprintf('[iLQR_V2]: Time to compute num gradients : %f \n',ddp.deriv_time);

ddp.X_ref = X;
ddp.U_ref = U;
ddp.K = K;
ddp.l = l;
% ddp.Quus  = Quus;
% ddp.Quxs  = Quxs;
% ddp.Qus   = Qus;
ddp.total_costs = total_costs;
end
