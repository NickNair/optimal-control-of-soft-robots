function adj_xi = adj_xi(xi)
% adj_xi: Computes the adjoint representation of an se(3) element
%
% Inputs:
%   xi - 6x1 vector representing an element of se(3):
%        - xi(1:3): Rotation vector (k)
%        - xi(4:6): Translation vector (u)
%
% Outputs:
%   adj_xi - 6x6 matrix representing the adjoint operator of se(3)
%
% Description:
%   The adjoint representation is a 6x6 matrix that combines the skew-symmetric
%   matrix (hat) of the rotation vector and the translation vector. It is used
%   to compute transformations in the Lie algebra of SE(3).

    % Extract rotation (k) and translation (u) components
    k = xi(1:3);
    u = xi(4:6);

    % Construct the adjoint operator
    adj_xi = [ hat(k), zeros(3, 3);  % Upper-left: hat(k)
               hat(u),   hat(k) ];   % Lower-left: hat(u), lower-right: hat(k)
end
