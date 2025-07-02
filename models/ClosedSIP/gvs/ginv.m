function g = ginv(g)
% ginv: Computes the inverse of a homogeneous transformation matrix in SE(3)
%
% Inputs:
%   g - A 4x4 homogeneous transformation matrix in SE(3)
%
% Outputs:
%   g - The inverse of the input homogeneous transformation matrix
%
% Description:
% This function computes the inverse of a homogeneous transformation matrix
% based on the properties of rigid body transformations in SE(3).
% The inverse is computed using the transpose of the rotational part and
% the transformed position vector.

    % Validate input size
    if size(g, 1) ~= 4 || size(g, 2) ~= 4
        error("Input must be a 4x4 homogeneous transformation matrix.");
    end

    % Compute the inverse of the homogeneous transformation matrix
    R = g(1:3, 1:3);          % Extract rotation matrix
    p = g(1:3, 4);            % Extract translation vector
    g = [R', -R' * p;         % Inverse consists of transposed rotation and transformed position
         0, 0, 0, 1];         % Homogeneous part remains unchanged
end
