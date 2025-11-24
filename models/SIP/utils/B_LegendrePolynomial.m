function B = B_LegendrePolynomial(X, Bdof, Bodr)
% B_LegendrePolynomial
%   Build matrix of Legendre basis terms per strain component.
%   Inputs:
%     X    : scalar in [0, 1]
%     Bdof : 6x1 vector of 0/1 flags (enabled modes)
%     Bodr : 6x1 vector of orders per strain component
%   Output:
%     B    : 6 x dof matrix (dof = sum(Bdof .* (Bodr + 1)))

    % Map X from [0,1] to [-1,1]
    x = 2.0 * X - 1.0;

    % Ensure correct shapes
    Bdof = Bdof(:); Bodr = Bodr(:);
    if numel(Bdof) ~= 6 || numel(Bodr) ~= 6
        error('Bdof and Bodr must be 6x1 vectors.');
    end

    % Total degrees of freedom
    dof = sum(Bdof .* (Bodr + 1));
    B = zeros(6, dof);  % initialize

    k = 1; % column index
    for i = 1:6
        n_terms = Bdof(i) * (Bodr(i) + 1);
        if n_terms == 0
            continue
        end

        % Legendre recursion initialization
        P0 = 1.0;   % P0(x) = 1
        P1 = x;     % P1(x) = x

        for j = 1:n_terms
            if j == 1
                B(i, k) = P0;
            elseif j == 2
                B(i, k) = P1;
            else
                n   = j - 2;              % recursion index
                P1t = P1;
                P1  = ((2*n + 1) * x * P1 - n * P0) / (n + 1);
                P0  = P1t;
                B(i, k) = P1;
            end
            k = k + 1;
        end
    end
end
