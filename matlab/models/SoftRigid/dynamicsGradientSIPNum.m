function [dFD_dq,dFD_dqd]=dynamicsGradientSIPNum(x,u,prop)

    ndof = prop.ndof;
    f   = dynamicsSoftFuruta(x ,u,prop);
    FD  = f(ndof+1:end);
    eps = 1e-4;

    dFD_dq  = zeros(ndof,ndof);
    dFD_dqd = zeros(ndof,ndof);

    for i=1:ndof
        dir = zeros(2*ndof,1);
        dir(i) = 1 ;
        f = dynamicsSoftFuruta(x + eps*dir,u,prop) ;
        FD_eps  = f(ndof+1:end);
        dFD_dq(:,i) = (FD_eps- FD)/eps;
        dir = zeros(2*ndof,1);
        dir(ndof+ i) = 1 ;
        f = dynamicsSoftFuruta(x + eps*dir,u,prop) ;
        FD_eps  = f(ndof+1:end);
        dFD_dqd(:,i) = (FD_eps- FD)/eps;
    end

end