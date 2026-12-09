% Script to compare my implementation of the SIP model(using GVS) with
% SoRoSim for the following cases
% a) unactuated SIP under gravity for 1e6 stiffness and b) 1e5 stiffness
% c) external moment at the tip d) external force at the tip
% e) external moment at the tip for SIP with 6DOF


clc;
clear;
close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths('SIP');



flag = 1;

%% Case a) Unactuated SIP undergravity E = 1e6 Pa

load(data_path(fullfile('mat','case_a.mat')));
load(data_path(fullfile('mat','case_a_sorosim.mat')));

tspan =0:0.01:5;%;  % Time span for simulation
x0 = 1e-1*ones(4,1);
[t, y] = ode45(@(t, x) dynamicsSIP(x, 0 ,prop), 0:0.01:5, x0);

plot_states(y,y_soro,t,"states_case_a");

if flag
    shape_sim(y,points_time,t,prop,"case_a");
end

plot_equilib(qeq, 0,prop,"eq_case_a");

%% Case b) Unactuated SIP undergravity E = 1e5 Pa

load(data_path(fullfile('mat','case_b.mat')));
load(data_path(fullfile('mat','case_b_sorosim.mat')));

tspan =0:0.01:5;%;  % Time span for simulation
x0 = 1e-1*ones(4,1);
[t, y] = ode45(@(t, x) dynamicsSIP(x, 0 ,prop), 0:0.01:5, x0);

plot_states(y,y_soro,t,"states_case_b");

if flag
    shape_sim(y,points_time,t,prop,"case_b");
end

plot_equilib(qeq, 0 ,prop,"eq_case_b");

%% Case c) external moment at the tip 1 Nm

load(data_path(fullfile('mat','case_a.mat')));
load(data_path(fullfile('mat','case_c_sorosim.mat')));

tspan =0:0.01:5;%;  % Time span for simulation
x0 = zeros(4,1);
[t, y] = ode45(@(t, x) dynamicsSIP(x, 1 ,prop), 0:0.01:5, x0);

plot_states(y,y_soro,t,"states_case_c");

if flag
    shape_sim(y,points_time,t,prop,"case_c");
end

plot_equilib(qeq, 1, prop,"eq_case_c");

%% Case d) TODO

%% Case e) external moment at the tip(follower) for SIP with 6DOF

load(data_path(fullfile('mat','case_e.mat')));
load(data_path(fullfile('mat','case_e_sorosim.mat')));

tspan =0:0.01:5;%;  % Time span for simulation
x0 = [0.1*ones(6,1);zeros(6,1)];
options = odeset('RelTol',1e-3,'AbsTol',1e-6);
[t, y] = ode45(@(t, x) dynamicsSIP(x, 1 ,prop), 0:0.01:5, x0,options);

subplot(1,2,1);
stairs(t,y,"LineWidth",2);
xlabel('time (s)');
ylabel('States($q_0$, $q_1$, $q_2$,$q_3$,$q_4$,$q_5$,$q_6$)',Interpreter='latex');
title('State Evolution : SoRoSim');
grid on;
subplot(1,2,2);
stairs(t,y_soro,"LineWidth",2);
xlabel('time (s)');
ylabel('States($q_0$, $q_1$, $q_2$,$q_3$,$q_4$,$q_5$,$q_6$)',Interpreter='latex');
title('State Evolution : SoRoSim');
grid on;
saveas(gcf, results_path('plots','sip_validation','states_case_e.eps'),'epsc');
% plot_states(y,y_soro,t,"states_case_e");
% 
if flag
    shape_sim3D(y,points_time,t,prop,"case_e");
end
% 
plot_equilib(qeq, 1, prop,"eq_case_e");



%% Functions
function []=plot_states(y,y_soro,tspan,name)
    close all;
    figure;
    subplot(1,2,1);
    stairs(tspan, y(1:end,1), 'r', 'LineWidth', 2); % Blue line, thicker
    hold on;
    stairs(tspan, y(1:end,2), 'b', 'LineWidth', 2); % Black dashed line
    hold off;
    
    xlabel('time (s)');
    ylabel('States($q_0$, $q_1$)',Interpreter='latex');
    title('State Evolution : My Implementation');
    grid on;
    
    subplot(1,2,2);
    stairs(tspan, y_soro(1:end,1), 'r', 'LineWidth', 2); % Blue line, thicker
    hold on;
    stairs(tspan, y_soro(1:end,2), 'b', 'LineWidth', 2); % Black dashed line
    hold off;
    
    xlabel('time (s)');
    ylabel('States($q_0$, $q_1$)',Interpreter='latex');
    title('State Evolution : SoRoSim');
    grid on;
    saveas(gcf, results_path('plots','sip_validation',[name '.eps']),'epsc');
end
function []=shape_sim(y,points_time,t,prop,name)
    close all;
    figure;
    tip_pos_err = zeros(length(y),1);
    % Visualize the dynamic evolution of the robot
    writerObj = VideoWriter(results_path('plots','sip_validation',[name '.avi']));
    writerObj.FrameRate = 30;
    open(writerObj);
    for i = 1:length(y)
        
        % Compute points using forward kinematics for the current state
        points = FK_points(y(i, 1:prop.ndof)', prop);
        points2 = points_time{i};
        % Plot the robot's configuration in 3D space
        plot(points(1, :), points(3, :), 'LineWidth', 150*prop.r,"Color",'b'); 
        hold on;
        plot(points2(1, :), points2(3, :), 'LineWidth', 100*prop.r,"Color",'r'); 
        tip_pos_err(i)  = norm(points(:,end)-points2(:,end)) ;
        hold off;
        title("Time:"+(0.01*i))
        xlim([-1 1]);
        ylim([-1 1]);
        zlim([-1 1]);
        xlabel("X-axis");
        ylabel("Y-axis");
        zlabel("Z-axis");
        grid on;
        legend(["My Sim", "SoRoSim"]);
        M(i) = getframe(gcf);  % Capture the frame for animation
        writeVideo(writerObj, M(i));
    end
    close(writerObj);

    close all;
    figure;
    plot(t,tip_pos_err,"LineWidth",2);
    title("Tip Positon Error $\vert x_{Nsim} - x_{Sorosim} \vert $","Interpreter","latex");
    xlabel("time $(t)$","Interpreter","latex");
    ylabel("$\vert x_{Nsim} - x_{Sorosim} \vert $","Interpreter","latex");
    grid on;
    saveas(gcf, results_path('plots','sip_validation',[name '.eps']),'epsc');
end

function []=plot_equilib(qeq,u,prop,name)
    close all;
    figure;
    q_eq = fsolve(@(q) equilibriumSIP(q, u, prop), [0 ; 0]);  % Solve for equilibrium
    points = FK(q_eq, prop);
    plot(points(1, :),points(3, :), 'LineWidth', 4);
    hold on;
    points = FK(qeq, prop);
    % Plot the robot's configuration in 3D space
    plot(points(1, :),points(3, :), 'LineWidth', 2);
    axis equal;
    legend(["Nikhil Sim","SoroSim"]);
    grid on;
    
    ylim([-1 1]);
    xlim([-1 1]);
    saveas(gcf, results_path('plots','sip_validation',[name '.eps']),'epsc');
end


function []=shape_sim3D(y,points_time,t,prop,name)
    close all;
    figure;
    tip_pos_err = zeros(length(y),1);
    % Visualize the dynamic evolution of the robot
    writerObj = VideoWriter(results_path('plots','sip_validation',[name '.avi']));
    writerObj.FrameRate = 30;
    open(writerObj);
    for i = 1:length(y)
        
        % Compute points using forward kinematics for the current state
        points = FK_points(y(i, 1:prop.ndof)', prop);
        points2 = points_time{i};
        % Plot the robot's configuration in 3D space
        plot3(points(1, :),points(2, : ),points(3, :), 'LineWidth', 150*prop.r,"Color",'b'); 
        hold on;
        plot3(points2(1, :), points2(2,:),points2(3, :), 'LineWidth', 100*prop.r,"Color",'r'); 
        tip_pos_err(i)  = norm(points(:,end)-points2(:,end)) ;
        hold off;
        title("Time:"+(0.01*i))
        xlim([-1 1]);
        ylim([-1 1]);
        zlim([-1 1]);
        xlabel("X-axis");
        ylabel("Y-axis");
        zlabel("Z-axis");
        grid on;
        legend(["My Sim", "SoRoSim"]);
        M(i) = getframe(gcf);  % Capture the frame for animation
        writeVideo(writerObj, M(i));
    end
    close(writerObj);

    close all;
    figure;
    plot(t,tip_pos_err,"LineWidth",2);
    title("Tip Positon Error $\vert x_{Nsim} - x_{Sorosim} \vert $","Interpreter","latex");
    xlabel("time $(t)$","Interpreter","latex");
    ylabel("$\vert x_{Nsim} - x_{Sorosim} \vert $","Interpreter","latex");
    grid on;
    saveas(gcf, results_path('plots','sip_validation',[name '.eps']),'epsc');
end
