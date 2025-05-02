function D = computeD(prop)
% computeK: Computes the stiffness matrix for a soft robot
%
% Inputs:
%   prop - Structure containing robot properties, including:
%          - G: Shear modulus
%          - E: Young's modulus
%          - M_bar: Screw inertia density matrix (6x6 diagonal)
%          - B: Function handle for strain-displacement matrix
%          - L: Length of the robot
%
% Outputs:
%   K - Stiffness matrix (size ndof x ndof, where ndof is determined by B)
%
% Description:
%   This function computes the stiffness matrix of the soft robot by integrating
%   the weighted strain-displacement matrix over the length of the robot. The 
%   integration is performed numerically using MATLAB's `integral` function.

    % Construct the material property matrix (Sigma)
    % Upsilon = prop.v * diag([1, 3, 3, 3, 1, 1] .* diag(prop.M_bar)');

    % Define the integrand: B(X)' * Sigma * B(X)
    integrand = @(X) (prop.B_soft(X)') * prop.Upsilon * (prop.B_soft(X));

    % Compute the stiffness matrix by integrating over the robot's length
    % D = integral(integrand, 0, prop.L, 'ArrayValued', true);

    [Xs, Ws, np] = GaussQuadrature(10);
    ndof_soft = size(prop.B_soft,2);
    D = zeros(ndof_soft,ndof_soft);
    for i=1:np
        D = D + Ws(i)*integrand(Xs(i));
    end

    D = blkdiag(zeros(3,3),D);

end
