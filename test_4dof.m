%% Properties for 2D GVS Model

% Load properties of 2D SIP model
prop.L = 1;  % Total length of the soft robot
prop.B = @(X) [0 0 0 0; 1 X X^2 X^3; zeros(4, 4)];  % Basis function for curvature modeling
prop.ndof = 4;
prop.h = 0.01;  % Spatial discretization step size
prop.xi_star = [0; 0; 0; 1; 0; 0];  % Reference strain (desired strain)
prop.g_X_init = eye(4);  % Initial transformation matrix (identity matrix)
prop.g_X_init(:,1) = [0 ; 0 ; 1 ; 0 ];
prop.g_X_init(:,3) = [-1 ; 0 ; 0  ; 0];
prop.dist = 0;

% load("properties.mat");
% Material properties
prop.E = 1e6;  % Young's modulus (elasticity)
prop.v = 0.5;  % Poisson's ratio
prop.G = prop.E/(2*(1+prop.v));  % Shear modulus (rigidity)
prop.r = 0.03;
Jy = (pi/4)*prop.r^4;
Jz = Jy;
Jx = Jy + Jz;
A  = pi*prop.r^2;
prop.M_bar = 1e3 * diag([Jx, Jy,Jz, A, A ,A]);  % Screw inertia density matrix
prop.Sigma = diag([prop.G*Jx, prop.E*Jy, prop.E*Jz, A*prop.E, A*prop.G, A*prop.G]);
prop.Upsilon = 1e4 * diag([Jx, 3*Jy, 3*Jz, 3*A, A, A]);
prop.K = computeK(prop);  % Stiffness matrix
prop.D = computeD(prop);  % Damping matrix
prop.G_bar = [0; 0; 0; 0; 0; -9.81]; 


tspan =0:0.01:5;%;  % Time span for simulation
x0 = 1e-1*ones(8,1);
[t, y] = ode45(@(t, x) dynamicsSIP(x, 0 ,prop), 0:0.01:5, x0);


figure;
% Visualize the dynamic evolution of the robot
writerObj = VideoWriter('myVideo.avi');
writerObj.FrameRate = 30;
open(writerObj);
for i = 1:length(y)
    % Compute points using forward kinematics for the current state
    points = FK(y(i, 1:prop.ndof)', prop);
    % Plot the robot's configuration in 3D space
    % if i == 1
    %     col = 'g';
    % elseif i==301
    %     col='r';
    % else
    %     col = [.90;.90;.90];
    % end
    plot(points(1, :), points(3, :), 'LineWidth', 150*prop.r); 
    % hold on;
    % points = FK(X(i, 1:prop.ndof)', prop);
    % plot(points(1, :), points(3, :), 'LineWidth', 150*prop.r); 
    % hold off;
    % title("Stiffness:  1e5 Pa ; Time:"+(prop.dt*i))
    % axis equal;
    xlim([-1 1]);
    ylim([-1 1]);
    zlim([-1 1]);
    xlabel("X-axis");
    ylabel("Y-axis");
    zlabel("Z-axis");
    grid on;
    % legend(["Rollout","Reference"])
    % view(0,0)
    M(i) = getframe(gcf);  % Capture the frame for animation
    writeVideo(writerObj, M(i));
end