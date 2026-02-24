function a_hat = hat(a)
% hat: Computes the matrix representation of a vector in the Lie algebra
%
% Inputs:
%   a - Vector in R^3 (rotation) or R^6 (rigid body twist)
%
% Outputs:
%   a_hat - Skew-symmetric matrix in so(3) for R^3 input
%           or augmented matrix in se(3) for R^6 input
%
% Description:
% The hat operator maps a vector to its corresponding matrix in the Lie algebra.
% For R^3 input, it computes the skew-symmetric matrix (so(3)).
% For R^6 input, it computes the augmented matrix (se(3)) used in rigid body mechanics.
%
% Examples:
%   For R^3 input:
%     a = [1; 2; 3];
%     a_hat = hat(a);
%
%   For R^6 input:
%     a = [1; 2; 3; 4; 5; 6];
%     a_hat = hat(a);

    % Handle R^3 input (so(3))
    if size(a, 1) == 3
        a_hat = [  0    -a(3)  a(2);
                  a(3)   0   -a(1);
                 -a(2)  a(1)   0 ];
    
    % Handle R^6 input (se(3))
    elseif size(a, 1) == 6
        u = a(4:6);  % Translational components
        k_hat = [  0    -a(3)  a(2);
                  a(3)   0   -a(1);
                 -a(2)  a(1)   0 ];  % Rotational components (so(3))
        a_hat = [k_hat, u; zeros(1, 4)];
    
    % Handle invalid input dimensions
    else
        error("Input vector must be of size 3 or 6.");
    end
end
