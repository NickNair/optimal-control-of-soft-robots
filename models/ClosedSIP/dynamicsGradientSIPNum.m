function [dFD_dq,dFD_dqd,dFD_dU]=dynamicsGradientSIPNum(x,u,prop)

    ndof = prop.ndof;
    nu   = numel(u);
    f   = dynamicsRSIP(x ,u,prop);
    FD  = f(ndof+1:end);
    eps = 1e-4;

    dFD_dq  = zeros(ndof,ndof);
    dFD_dqd = zeros(ndof,ndof);

    dFD_dU   = zeros(ndof, nu);


    for i=1:ndof
        dir = zeros(2*ndof,1);
        dir(i) = 1 ;
        f = dynamicsRSIP(x + eps*dir,u,prop) ;
        FD_eps  = f(ndof+1:end);
        dFD_dq(:,i) = (FD_eps- FD)/eps;
        dir = zeros(2*ndof,1);
        dir(ndof+ i) = 1 ;
        f = dynamicsRSIP(x + eps*dir,u,prop) ;
        FD_eps  = f(ndof+1:end);
        dFD_dqd(:,i) = (FD_eps- FD)/eps;
    end
    %% derivatives w.r.t. control inputs u
    for j = 1:nu
        du         = zeros(nu,1);
        du(j)      = 1;
        f_eps      = dynamicsRSIP(x, u + eps*du, prop);
        dFD_dU(:,j) = (f_eps(ndof+1:end) - FD) / eps;
    end
end