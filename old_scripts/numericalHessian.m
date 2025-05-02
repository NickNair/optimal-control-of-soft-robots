function H = numericalHessian(f, x)
% Computes the full Hessian tensor of a vector-valued function f at x
% f: R^n -> R^m
% Output: H is (m x n x n), where H(i,:,:) is the Hessian of f_i

x = x(:);  % ensure column vector
n = length(x);
fx = f(x);
m = length(fx);
H = zeros(m, n, n);

h = 1e-3;

for i = 1:n
    for j = 1:n
        x_ijp = x;
        x_ijm = x;
        x_ipj = x;
        x_imj = x;

        x_ijp(i) = x_ijp(i) + h;
        x_ijp(j) = x_ijp(j) + h;

        x_ijm(i) = x_ijm(i) + h;
        x_ijm(j) = x_ijm(j) - h;

        x_ipj(i) = x_ipj(i) - h;
        x_ipj(j) = x_ipj(j) + h;

        x_imj(i) = x_imj(i) - h;
        x_imj(j) = x_imj(j) - h;

        df = (f(x_ijp) - f(x_ijm) - f(x_ipj) + f(x_imj)) / (4*h^2);

        for k = 1:m
            H(k, i, j) = df(k);
        end
    end
end
end
