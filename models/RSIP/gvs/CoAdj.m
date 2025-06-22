function CoAdj = CoAdj(g)
% Adj: Computes the adjoint matrix of an SE(3) transformation matrix
%
% Inputs:
%   g - 4x4 transformation matrix (element of SE(3)), where:
%       - g(1:3, 1:3): Rotation matrix
%       - g(1:3, 4): Translation vector
%
% Outputs:
%   Adj - 6x6 adjoint matrix of SE(3)
%
% Description:
%   The adjoint matrix maps elements of the Lie algebra (se(3)) between
%   different coordinate frames. It is constructed from the rotation matrix
%   and translation vector of the SE(3) transformation.

    % Extract rotation matrix (R) and translation vector (t)
    R = g(1:3, 1:3);
    t = g(1:3, 4);

    % Skew-symmetric matrix of the translation vector
    t_hat = hat(t);

    % Construct the adjoint matrix
    CoAdj = [R, t_hat * R;        % Upper-left: Rotation
             zeros(3, 3), R];         % Lower-left: t_hat * R, Lower-right: Rotation
end
