function K = Copy_of_computeK(prop)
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
    % Sigma = diag([prop.G, prop.E, prop.E, prop.E, prop.G, prop.G] .* diag(prop.M_bar)');

    % Define the integrand: B(X)' * Sigma * B(X)
    integrand = @(X) (prop.B(X)') * prop.Sigma * (prop.B(X));

    % Compute the stiffness matrix by integrating over the robot's length
    % K = integral(integrand, 0, prop.L, 'ArrayValued', true);

    [Xs, Ws, np] = Copy_of_GaussQuadrature(5,0.5);

    K = zeros(prop.ndof,prop.ndof);
    for i=1:np
        K = K + Ws(i)*integrand(Xs(i));
    end


end
