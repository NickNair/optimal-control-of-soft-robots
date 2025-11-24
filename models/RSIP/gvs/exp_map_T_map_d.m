function [g, Tg, Tgd] = exp_map_T_map_d(Omega, Omegad) % adapted from Sorosim
% exp_map_T_map_d: Computes the exponential map and associated transformation matrices
%
% Inputs:
%   Omega  - Element of the Lie algebra se(3), representing a twist (6x1 vector)
%   Omegad - Time derivative of Omega (6x1 vector)
%
% Outputs:
%   g      - Exponential map of Omega, an element of SE(3) (4x4 matrix)
%   Tg     - Transformation matrix derived from Omega, used in integration
%   Tgd    - Time derivative of Tg
%

    % Extract rotational (k) and translational (u) components
    k      = Omega(1:3);        % Rotational part
    theta  = norm(k);           % Magnitude of rotational part
    kd     = Omegad(1:3);       % Derivative of rotational part
    thetad = (kd' * k) / theta; % Derivative of theta

    % Compute adjoint operators and their derivatives
    Omegahat  = hat(Omega);     % Skew-symmetric matrix for Omega
    adjOmega  = adj_xi(Omega);  % Adjoint operator for Omega
    adjOmegad = adj_xi(Omegad); % Adjoint operator for Omegad

    % Handle small theta case with first-order approximations
    if theta <= 1e-2

        g   = eye(4) + Omegahat;
        Tg  = eye(6) + 0.5 * adjOmega;
        Tgd = 0.5 * adjOmegad;

        % f1 = 1/2;
        % f2 = 1/6;
        % f3 = 1/24;
        % f4 = 1/120;
        % Omegahat2 = Omegahat * Omegahat ;
        % Omegahat3 = Omegahat2 * Omegahat;
        % 
        % adjO2 = adjOmega * adjOmega;
        % adjO3 = adjO2 * adjOmega;
        % adjO4 = adjO3 * adjOmega;
        % 
        % adjOd2 = adjOmegad * adjOmega + adjOmega * adjOmegad;
        % adjOd3 = adjOd2 * adjOmega + adjO2 * adjOmegad;
        % adjOd4 = adjOd3 * adjOmega + adjO3 * adjOmegad;
        % 
        % g   = eye(4) + Omegahat + Omegahat2/2 + Omegahat3/6;
        % Tg  = eye(6) + 0.5 * adjOmega + f1*adjOmega + f2*adjO2 + f3*adjO3 + f4*adjO4;
        % Tgd = f1 * adjOmegad + f2 * adjOd2 + f3 * adjOd3 + f4 * adjOd4;

    else
        % Precompute powers of Omega and adjoint operators
        Omegahatp2 = Omegahat * Omegahat;
        Omegahatp3 = Omegahatp2 * Omegahat;

        adjOmegap2 = adjOmega * adjOmega;
        adjOmegap3 = adjOmegap2 * adjOmega;
        adjOmegap4 = adjOmegap3 * adjOmega;

        adjOmegad2 = adjOmegad * adjOmega + adjOmega * adjOmegad;
        adjOmegad3 = adjOmegad2 * adjOmega + adjOmegap2 * adjOmegad;
        adjOmegad4 = adjOmegad3 * adjOmega + adjOmegap3 * adjOmegad;

        % Precompute trigonometric terms and their powers
        tp2 = theta^2;
        tp3 = tp2 * theta;
        tp4 = tp3 * theta;
        tp5 = tp4 * theta;
        tp6 = tp5 * theta;

        sintheta = sin(theta);
        costheta = cos(theta);

        % Higher-order terms for g, Tg, and Tgd
        t1 = theta * sintheta;
        t2 = theta * costheta;
        t3 = -8 + (8 - tp2) * costheta + 5 * t1;
        t4 = -8 * theta + (15 - tp2) * sintheta - 7 * t2;
        t5 = (4 - 4 * costheta - t1) / (2 * tp2);
        t6 = (4 * theta - 5 * sintheta + t2) / (2 * tp3);
        t7 = (2 - 2 * costheta - t1) / (2 * tp4);
        t8 = (2 * theta - 3 * sintheta + t2) / (2 * tp5);

        % Compute exponential map g
        g = eye(4) + Omegahat + ...
            (1 - costheta) / tp2 * Omegahatp2 + ...
            ((theta - sintheta) / tp3) * Omegahatp3;

        % Compute transformation matrix Tg
        Tg = eye(6) + t5 * adjOmega + ...
             t6 * adjOmegap2 + ...
             t7 * adjOmegap3 + ...
             t8 * adjOmegap4;

        % Compute derivative of Tg (Tgd)
        Tgd = (thetad * (t3) / (2 * tp3)) * adjOmega + t5 * adjOmegad + ...
              (thetad * (t4) / (2 * tp4)) * adjOmegap2 + t6 * adjOmegad2 + ...
              (thetad * (t3) / (2 * tp5)) * adjOmegap3 + t7 * adjOmegad3 + ...
              (thetad * (t4) / (2 * tp6)) * adjOmegap4 + t8 * adjOmegad4;
    end
end
