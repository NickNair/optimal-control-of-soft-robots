classdef QuadraticCost
    properties
        Q       % Running state cost matrix
        R       % Running control cost matrix
        Qf      % Terminal state cost matrix
        x_goal  % Desired state trajectory (N+1 x Nx)
        u_goal  % Desired control trajectory (N x Nu)
        N       % Horizon length
        Nc      % Terminal cost horizon (how many steps use Qf)
    end

    methods
        function obj = QuadraticCost(Q, R, Qf, x_goal, u_goal, Nc)
            obj.Q = Q;
            obj.R = R;
            obj.Qf = Qf;
            obj.x_goal = x_goal;
            obj.u_goal = u_goal;
            obj.N = size(x_goal, 1) - 1;
            obj.Nc = Nc;
        end

        function cost = runningCost(obj, x, u, i)
            dx = x - obj.x_goal(i, :)';
            du = u - obj.u_goal(i, :)';

            if i > obj.N - obj.Nc
                Q_eff = obj.Qf;
            else
                Q_eff = obj.Q;
            end

            cost = 0.5 * dx' * Q_eff * dx + 0.5 * du' * obj.R * du;
        end

        function cost = terminalCost(obj, x)
            dx = x - obj.x_goal(end, :)';
            cost = 0.5 * dx' * obj.Qf * dx;
        end

        function [lx, lu, lxx, luu, lux] = runningDerivatives(obj, x, u, i)
            dx = x - obj.x_goal(i, :)';
            du = u - obj.u_goal(i, :)';

            if i > obj.N - obj.Nc
                Q_eff = obj.Qf;
            else
                Q_eff = obj.Q;
            end

            lx = Q_eff * dx;
            lu = obj.R * du;
            lxx = Q_eff;
            luu = obj.R;
            lux = zeros(length(u), length(x));
        end

        function [lx, lxx] = terminalDerivatives(obj, x)
            dx = x - obj.x_goal(end, :)';
            lx = obj.Qf * dx;
            lxx = obj.Qf;
        end
    end
end
