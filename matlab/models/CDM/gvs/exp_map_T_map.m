function [g, Tg] = exp_map_T_map(Omega) % adapted from Sorosim
% exp_map_T_map: Computes the exponential map and tangent map for a twist in se(3)
%
% Inputs:
%   Omega - A 6x1 vector representing the twist in se(3). 
%           The first 3 elements represent the angular part (rotation),
%           and the last 3 elements represent the translational part.
%
% Outputs:
%   g  - 4x4 homogeneous transformation matrix in SE(3)
%   Tg - 6x6 tangent map matrix in SE(3)
%

    % Extract the angular part (k) and compute its norm (theta)
    k = Omega(1:3);
    theta = norm(k);
    
    % Compute the hat map (Omegahat) and adjoint operator (adjOmega)
    Omegahat = hat(Omega);
    adjOmega = adj_xi(Omega);
    
    % Handle small theta values with Taylor series expansion
    if theta <= 1e-6
        g = eye(4) + Omegahat;
        Tg = eye(6) + 0.5 * adjOmega;
    else
        % Precompute powers of Omegahat and adjOmega for efficiency
        Omegahatp2 = Omegahat * Omegahat;
        Omegahatp3 = Omegahatp2 * Omegahat;
        
        adjOmegap2 = adjOmega * adjOmega;
        adjOmegap3 = adjOmegap2 * adjOmega;
        adjOmegap4 = adjOmegap3 * adjOmega;
        
        % Precompute powers of theta and trigonometric functions
        tp2 = theta^2;
        tp3 = theta^3;
        tp4 = theta^4;
        tp5 = theta^5;
        
        sintheta = sin(theta);
        costheta = cos(theta);
        
        t1 = theta * sintheta;
        t2 = theta * costheta;
        
        % Compute the exponential map (g)
        g = eye(4) + Omegahat + ...
            ((1 - costheta) / tp2) * Omegahatp2 + ...
            ((theta - sintheta) / tp3) * Omegahatp3;
        
        % Compute the tangent map (Tg)
        Tg = eye(6) + ...
             ((4 - 4 * costheta - t1) / (2 * tp2)) * adjOmega + ...
             ((4 * theta - 5 * sintheta + t2) / (2 * tp3)) * adjOmegap2 + ...
             ((2 - 2 * costheta - t1) / (2 * tp4)) * adjOmegap3 + ...
             ((2 * theta - 3 * sintheta + t2) / (2 * tp5)) * adjOmegap4;
    end
end
