classdef CostTaskSpace
    properties
        Qp       % Task-space cost matrix
        Qx       % State tracking cost matrix
        R        % Control cost matrix
        Qp_f     % Terminal task-space cost matrix
        Qx_f     % Terminal state cost matrix

        p_goal   % Desired end-effector position (3x1)
        x_goal   % Desired state trajectory (N+1 x Nx)
        u_goal   % Desired control trajectory (N x Nu)

        h        % FK function handle: p = h(x)
        eps      % Finite difference step size
    end

    methods
        function obj = CostTaskSpace(Qp, Qx, R, Qp_f, Qx_f, p_goal, x_goal, u_goal, h_handle)
            obj.Qp = Qp;
            obj.Qx = Qx;
            obj.R = R;
            obj.Qp_f = Qp_f;
            obj.Qx_f = Qx_f;

            obj.p_goal = p_goal;
            obj.x_goal = x_goal;
            obj.u_goal = u_goal;
            obj.h = h_handle;
            obj.eps = 1e-6;
        end

        function cost = runningCost(obj, x, u, i)
            p = obj.h(x);
            dp = p - obj.p_goal;
            dx = x - obj.x_goal(i, :)';
            du = u - obj.u_goal(i, :)';
            cost = 0.5 * dp' * obj.Qp * dp + 0.5 * dx' * obj.Qx * dx + 0.5 * du' * obj.R * du;
        end

        function cost = terminalCost(obj, x)
            p = obj.h(x);
            dp = p - obj.p_goal;
            dx = x - obj.x_goal(end, :)';
            cost = 0.5 * dp' * obj.Qp_f * dp + 0.5 * dx' * obj.Qx_f * dx;
        end

        function [lx, lu, lxx, luu, lux] = runningDerivatives(obj, x, u, i)
            Nx = length(x);
            Nu = length(u);
            p = obj.h(x);
            dp = p - obj.p_goal;
            dx = x - obj.x_goal(i, :)';
            du = u - obj.u_goal(i, :)';

            J = obj.numericalJacobian(x);  % dp/dx

            lx = J' * obj.Qp * dp + obj.Qx * dx;
            lu = obj.R * du;
            lxx = J' * obj.Qp * J + obj.Qx;
            luu = obj.R;
            lux = zeros(Nu, Nx);
        end

        function [lx, lxx] = terminalDerivatives(obj, x)
            Nx = length(x);
            p = obj.h(x);
            dp = p - obj.p_goal;
            dx = x - obj.x_goal(end, :)';

            J = obj.numericalJacobian(x);

            lx = J' * obj.Qp_f * dp + obj.Qx_f * dx;
            lxx = J' * obj.Qp_f * J + obj.Qx_f;
        end

        function J = numericalJacobian(obj, x)
            Nx = length(x);
            J = zeros(3, Nx);  % p in R^3
            fx = obj.h(x);
            for i = 1:Nx
                dx = zeros(Nx,1);
                dx(i) = obj.eps;
                fx_plus = obj.h(x + dx);
                fx_minus = obj.h(x - dx);
                J(:, i) = (fx_plus - fx_minus) / (2 * obj.eps);
            end
        end
    end
end
