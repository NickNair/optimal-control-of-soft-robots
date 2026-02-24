function [omega, omegad, Z_h] = Magnus(h, X, prop, q, q_dot)
% Magnus: Computes the Magnus expansion and related matrix terms
%
% Inputs:
%   h      - Discretization step size
%   X      - Current material coordinate
%   prop   - Structure containing properties of the soft robot, including:
%            - B: Basis function handle for curvature modeling
%            - xi_star: Reference strain for the robot
%   q      - Generalized coordinates (strain-related degrees of freedom)
%   q_dot  - Time derivative of generalized coordinates (strain rates)
%
% Outputs:
%   omega  - Approximation of the Magnus expansion term (Lie algebra element)
%   omegad - Time derivative of the Magnus expansion term
%   Z_h    - Discretized spatial derivative term for integration (used in dynamics)
%
% Description:
% This function computes the Magnus expansion and its time derivative for a
% soft robot's dynamics or kinematics.

% The function also calculates the spatial discretization derivative term 
% \( Z_h \)
% 
% Appendix A of DOI:10.1177/02783649241262333.


    % Compute basis functions at Zanna collocation points
    B_Z1 = prop.B(X + (h/prop.L) * (1/2 - sqrt(3) / 6));  % First collocation point
    B_Z2 = prop.B(X + (h/prop.L) * (1/2 + sqrt(3) / 6));  % Second collocation point
    % Compute strains at the collocation points
    xi1 = B_Z1 * q + prop.xi_star;
    xi2 = B_Z2 * q + prop.xi_star;

    % Compute strain rates at the collocation points
    xi1d = B_Z1 * q_dot;
    xi2d = B_Z2 * q_dot;

    % Compute the adjoint operator and its action
    ad_xi1_xi2 = adj_xi(xi1) * xi2;

    % Compute the Magnus expansion approximation (omega)
    omega = (h / 2) * (xi1 + xi2) + ...
            (sqrt(3) * (h^2) / 12) * ad_xi1_xi2;

    % Compute the time derivative of the Magnus expansion (omegad)
    omegad = (h / 2) * (xi1d + xi2d) + ...
             (sqrt(3) * (h^2) / 12) * (adj_xi(xi1) * xi2d - adj_xi(xi2) * xi1d);

    
    % Compute the spatial discretization derivative term (Z_h)
    Z_h =  (h / 2) * (B_Z1 + B_Z2) + ...
          (sqrt(3) * (h^2) / 12) * (adj_xi(xi1) * B_Z2 - adj_xi(xi2) * B_Z1);
end
