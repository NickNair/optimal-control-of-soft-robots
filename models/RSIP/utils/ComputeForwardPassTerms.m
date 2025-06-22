function [omega,Z,g_h,T,S,Sd,f,fd,adjomegap,dSdq_qd,dSdq_qdd,dSddq_qd]= ComputeForwardPassTerms(h,B_Z1,B_Z2,q,qd,qdd,xi_star) %#codegen

    Zc      = sqrt(3)/12;
    I_theta = diag([1 1 1 0 0 0]);
    hp2     = h*h;
    Zchp2   = Zc*hp2;

    xi_Z1 = B_Z1*q + xi_star;
    xi_Z2 = B_Z2*q+  xi_star;

    xid_Z1 = B_Z1*qd;
    xid_Z2 = B_Z2*qd;

    xidd_Z1 = B_Z1*qdd;
    xidd_Z2 = B_Z2*qdd;

    omega   = h/2*(xi_Z1+xi_Z2)+Zchp2*adj_xi(xi_Z1)*xi_Z2;
    Z       = h/2*(B_Z1+B_Z2)+Zchp2*(adj_xi(xi_Z1)*B_Z2-adj_xi(xi_Z2)*B_Z1);
    omegad  = Z*qd;
    Zd      = Zchp2*(adj_xi(xid_Z1)*B_Z2-adj_xi(xid_Z2)*B_Z1);
    Zdd     = Zchp2*(adj_xi(xidd_Z1)*B_Z2-adj_xi(xidd_Z2)*B_Z1);

    %% defining T, Td, f, fd, fdd, adjomegap (powers of adjomega)

    f   = zeros(4,1);
    fd  = zeros(4,1);
    fdd = zeros(4,1);

    adjomegap  = zeros(24,6); %all powers of adjGamma || INCLUDE POWER OF 0 to avoid an if
    adjomegapd = zeros(24,6); %derivative of adjGammap

    k      = omega(1:3);
    theta  = norm(k);
    kd     = omegad(1:3);
    thetad = (kd'*k)/theta;
    
    omegahat  = hat(omega);
    omegahatp2 = omegahat*omegahat;
    omegahatp3 = omegahatp2*omegahat;

    adjomegap(1:6,:)  = adj_xi(omega);
    adjomegap(7:12,:)  = adjomegap(1:6,:)*adjomegap(1:6,:);
    adjomegap(13:18,:) = adjomegap(7:12,:)*adjomegap(1:6,:);
    adjomegap(19:24,:) = adjomegap(13:18,:)*adjomegap(1:6,:);

    adjomegapd(1:6,:) = adj_xi(omegad);
    adjomegapd(7:12,:)  = adjomegapd(1:6,:)*adjomegap(1:6,:)+adjomegap(1:6,:)*adjomegapd(1:6,:);
    adjomegapd(13:18,:) = adjomegapd(7:12,:)*adjomegap(1:6,:)+adjomegap(7:12,:)*adjomegapd(1:6,:);
    adjomegapd(19:24,:) = adjomegapd(13:18,:)*adjomegap(1:6,:)+adjomegap(13:18,:)*adjomegapd(1:6,:);

    if (theta<=1e-2)
        g_h  = [1 0 0 0;0 1 0 0;0 0 1 0;0 0 0 1]+omegahat+omegahatp2/2+omegahatp3/6;

        f(1) = 1/2;
        f(2) = 1/6;
        f(3) = 1/24;
        f(4) = 1/120; %fd is already initialized to 0

        T  = [1 0 0 0 0 0;0 1 0 0 0 0;0 0 1 0 0 0;0 0 0 1 0 0;0 0 0 0 1 0;0 0 0 0 0 1]+f(1)*adjomegap(1:6,:)+f(2)*adjomegap(7:12,:)+f(3)*adjomegap(13:18,:)+f(4)*adjomegap(19:24,:);
        Td = f(1)*adjomegapd(1:6,:)+f(2)*adjomegapd(7:12,:)+f(3)*adjomegapd(13:18,:)+f(4)*adjomegapd(19:24,:);
    else
        
        tp2        = theta*theta;
        tp3        = tp2*theta;
        tp4        = tp3*theta;
        tp5        = tp4*theta;
        tp6        = tp5*theta;
        tp7        = tp6*theta;
        
        sintheta   = sin(theta);
        costheta   = cos(theta);
        
        t1 = theta*sintheta;
        t2 = theta*costheta;
        t3 = -8+(8-tp2)*costheta+5*t1;
        t4 = -8*theta+(15-tp2)*sintheta-7*t2;
        t3d = 5*sintheta+sintheta*(tp2 - 8)+3*theta*costheta;
        t4d = -8+5*theta*sintheta+(15-tp2)*costheta-7*costheta;
    
        f(1) = (4-4*costheta-t1)/(2*tp2);
        f(2) = (4*theta-5*sintheta+t2)/(2*tp3);
        f(3) = (2-2*costheta-t1)/(2*tp4);
        f(4) = (2*theta-3*sintheta+t2)/(2*tp5);
    
        fd(1) = (t3)/(2*tp3);
        fd(2) = (t4)/(2*tp4);
        fd(3) = (t3)/(2*tp5);
        fd(4) = (t4)/(2*tp6);
    
        fdd(1) = (theta*t3d-3*t3)/(2*tp4);
        fdd(2) = (theta*t4d-4*t4)/(2*tp5);
        fdd(3) = (theta*t3d-5*t3)/(2*tp6);
        fdd(4) = (theta*t4d-6*t4)/(2*tp7);
        
        g_h  = [1 0 0 0;0 1 0 0;0 0 1 0;0 0 0 1]+omegahat+...
              (1-costheta)/(tp2)*omegahatp2+...
              ((theta-sintheta)/(tp3))*omegahatp3;
        T  = [1 0 0 0 0 0;0 1 0 0 0 0;0 0 1 0 0 0;0 0 0 1 0 0;0 0 0 0 1 0;0 0 0 0 0 1]+f(1)*adjomegap(1:6,:)+...
             f(2)*adjomegap(7:12,:)+...
             f(3)*adjomegap(13:18,:)+...
             f(4)*adjomegap(19:24,:);
        Td = fd(1)*thetad*adjomegap(1:6,:)+f(1)*adjomegapd(1:6,:)+...
             fd(2)*thetad*adjomegap(7:12,:)+f(2)*adjomegapd(7:12,:)+...
             fd(3)*thetad*adjomegap(13:18,:)+f(3)*adjomegapd(13:18,:)+...
             fd(4)*thetad*adjomegap(19:24,:)+f(4)*adjomegapd(19:24,:);
    end

%% computation of dSdq_qd, dSdq_qdd, dSddq_qd, dSddqd_qd

    S  = T*Z;
    TZd = T*Zd;
    Sd = Td*Z+TZd;

    dSdq_qd  = TZd;
    dSdq_qdd = T*Zdd;
    dSddq_qd = Td*Zd;
    
    Zqdd = Z*qdd;
    Zdqd = Zd*qd;
    if (theta<=1e-2)
        for r=1:4 %1st for loop
            %nothing here as fd and fdd are zero
            for u=1:r %2nd for loop
                
                if u==1
                    adjomegap1 = eye(6);
                else
                    adjomegap1 = adjomegap((u-2)*6+1:6*(u-1),:); %adjomega^(u-1)
                end
                
                if u==r
                    adjomegap2 = eye(6);
                else
                    adjomegap2 = adjomegap((r-u-1)*6+1:6*(r-u),:); %adjomega^(r-u)
                end
                
                dSdq_qd  = dSdq_qd-f(r)*adjomegap1*adj_xi(adjomegap2*omegad)*Z;
                dSdq_qdd = dSdq_qdd-f(r)*adjomegap1*adj_xi(adjomegap2*Zqdd)*Z;
                dSddq_qd = dSddq_qd-f(r)*adjomegap1*adj_xi(adjomegap2*Zdqd)*Z-f(r)*adjomegap1*adj_xi(adjomegap2*omegad)*Zd;
    
                for p=1:u-1 %3rd for loop
    
                    if p==1
                        adjomegap3 = eye(6);
                    else
                        adjomegap3 = adjomegap((p-2)*6+1:6*(p-1),:); %adjomega^(p-1)
                    end
                    if p==u-1
                        adjomegap4 = eye(6);
                    else
                        adjomegap4 = adjomegap((u-p-2)*6+1:6*(u-p-1),:); %adjomega^(u-p-1)
                    end
                    dSddq_qd = dSddq_qd-f(r)*adjomegap3*adj_xi(adjomegap4*adjomegapd(1:6,:)*adjomegap2*omegad)*Z;
    
                end
    
                for p=1:r-u %3rd for loop
    
                    if p==1
                        adjomegap3 = eye(6);
                    else
                        adjomegap3 = adjomegap((p-2)*6+1:6*(p-1),:); %adjomega^(p-1)
                    end
                    if p==r-u
                        adjomegap4 = eye(6);
                    else
                        adjomegap4 = adjomegap((r-u-p-1)*6+1:6*(r-u-p),:); %adjomega^(r-u-p)
                    end
                    dSddq_qd = dSddq_qd-f(r)*adjomegap1*adjomegapd(1:6,:)*adjomegap3*adj_xi(adjomegap4*omegad)*Z;
    
                end
    
            end
        end
    else
        for r=1:4 %1st for loop
    
            dSdq_qd  = dSdq_qd+(1/theta)*fd(r)*adjomegap((r-1)*6+1:6*r,:)*omegad*omega'*I_theta*Z;
            dSdq_qdd = dSdq_qdd+(1/theta)*fd(r)*adjomegap((r-1)*6+1:6*r,:)*Zqdd*omega'*I_theta*Z;
            dSddq_qd = dSddq_qd+(1/theta)*fd(r)*adjomegap((r-1)*6+1:6*r,:)*Zdqd*omega'*I_theta*Z...
                               +(1/theta)*(fdd(r)*thetad*adjomegap((r-1)*6+1:6*r,:)+fd(r)*adjomegapd((r-1)*6+1:6*r,:))*omegad*omega'*I_theta*Z...
                               +(1/theta)*fd(r)*adjomegap((r-1)*6+1:6*r,:)*omegad*((omegad'-thetad/theta*omega')*I_theta*Z+omega'*I_theta*Zd);
            for u=1:r %2nd for loop
                
                if u==1
                    adjomegap1 = eye(6);
                else
                    adjomegap1 = adjomegap((u-2)*6+1:6*(u-1),:); %adjomega^(u-1)
                end
                
                if u==r
                    adjomegap2 = eye(6);
                else
                    adjomegap2 = adjomegap((r-u-1)*6+1:6*(r-u),:); %adjomega^(r-u)
                end
                
                dSdq_qd  = dSdq_qd-f(r)*adjomegap1*adj_xi(adjomegap2*omegad)*Z;
                dSdq_qdd = dSdq_qdd-f(r)*adjomegap1*adj_xi(adjomegap2*Zqdd)*Z;
                dSddq_qd = dSddq_qd-f(r)*adjomegap1*adj_xi(adjomegap2*Zdqd)*Z...
                                   -fd(r)*thetad*adjomegap1*adj_xi(adjomegap2*omegad)*Z...
                                   -f(r)*adjomegap1*adj_xi(adjomegap2*omegad)*Zd;
    
                for p=1:u-1 %3rd for loop
    
                    if p==1
                        adjomegap3 = eye(6);
                    else
                        adjomegap3 = adjomegap((p-2)*6+1:6*(p-1),:); %adjomega^(p-1)
                    end
                    if p==u-1
                        adjomegap4 = eye(6);
                    else
                        adjomegap4 = adjomegap((u-p-2)*6+1:6*(u-p-1),:); %adjomega^(u-p-1)
                    end
                    dSddq_qd = dSddq_qd-f(r)*adjomegap3*adj_xi(adjomegap4*adjomegapd(1:6,:)*adjomegap2*omegad)*Z;
    
                end
    
                for p=1:r-u %3rd for loop
    
                    if p==1
                        adjomegap3 = eye(6);
                    else
                        adjomegap3 = adjomegap((p-2)*6+1:6*(p-1),:); %adjomega^(p-1)
                    end
                    if p==r-u
                        adjomegap4 = eye(6);
                    else
                        adjomegap4 = adjomegap((r-u-p-1)*6+1:6*(r-u-p),:); %adjomega^(r-u-p)
                    end
                    dSddq_qd = dSddq_qd-f(r)*adjomegap1*adjomegapd(1:6,:)*adjomegap3*adj_xi(adjomegap4*omegad)*Z;
    
                end
    
            end
        end
    end


end
