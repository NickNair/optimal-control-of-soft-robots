clear; clc;

x = [1.0; 0.5];

% Define vector-valued dynamics f(x)
f = @(x) [x(1)^2 + sin(x(2));
          x(1)*x(2) + cos(x(1))];

% Compute Hessian tensor: H(i,:,:) = Hessian of f_i
H = numericalHessian(f, x);

% Exact Hessians for comparison
H1_exact = [2, 0;
            0, cos(x(2))];

H2_exact = [-cos(x(1)), 1;
             1,         0];

fprintf('Hessian of f1 (from tensor):\n');
disp(squeeze(H(1,:,:)));
disp('Exact:');
disp(H1_exact);

fprintf('\nHessian of f2 (from tensor):\n');
disp(squeeze(H(2,:,:)));
disp('Exact:');
disp(H2_exact);

fprintf('\nError f1:\n');
disp(squeeze(H(1,:,:)) - H1_exact);
fprintf('\nError f2:\n');
disp(squeeze(H(2,:,:)) - H2_exact);
