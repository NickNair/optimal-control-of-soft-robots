function [] = plot_robot(x,prop,timestamps)



figure('Position', [100, 100, 1200, 800])  % Large figure window
% Visualize the dynamic evolution of the robot
% writerObj = VideoWriter(prop.video_filename);
% writerObj.FrameRate = 100;
% open(writerObj);

if prop.video==1
writerObj = VideoWriter(prop.video_filename);
writerObj.FrameRate = 100;
open(writerObj);
end
% times = prop.dt:N*prop.dt;
% times = times + prop.dt;;
step = round(0.01/prop.dt);
% times = 1:100:600;
% times = times*0.01
for k= timestamps
    % i = round(times(j)*100)
    % Compute points using forward kinematics for the current state
    [points,X_patch,Y_patch,Z_patch,g,dp_start,dp_end] = FK(x(k, 1:prop.ndof)', prop);
    
    title(prop.title)
    % axis equal;
    
    grid on;
    
    plot3(0,0,0);
    hold on;    


    faces = [];

    for i = 1:size(X_patch,2)-1
        for j = 1:10
            jp1 = mod(j, 10) + 1;  % wrap around for circular shape
    
            % indices of the 4 corners of a quad
            v1 = (i-1)*10 + j;
            v2 = (i-1)*10 + jp1;
            v3 = i*10 + jp1;
            v4 = i*10 + j;
    
            % add as a face (quad or 2 triangles)
            faces(end+1, :) = [v1 v2 v3 v4];  % quad face
        end
    end
    col = [0 0 0.8];
    % if k >=1200 &&  k<= 1250
    %     col = [0.8 0 0];
    % end
    hold on;

    
    if k >=500 &&  k<= 550
        col = [0.8 0 0];
        B = dp_end(1:3) ;     % start point (x,y,z)
        A = B - [6*prop.r;0;0];      % end point
        d = B - A; 
        quiver3(A(1),A(2),A(3), d(1),d(2),d(3), 0, ... % 0 = no autoscale
    'LineWidth',3,'MaxHeadSize',1);

        
    end
    patch(X_patch,Y_patch,Z_patch,'g','EdgeColor','none','FaceAlpha', 0.5, 'BackFaceLighting', 'unlit','Faces', faces,'FaceColor', col);

   
    hold on;
    % xlim([-1.25 1.25]);
    % ylim([-0.25 0.25]);
    % zlim([-0.25 1.25]);
    axis equal;
    xlim([-0.25 1.0]);
    ylim([-0.25 0.25]);
    zlim([-0.6 1.25]);

    % xlim([-3.5 -2.0]);
    % ylim([-2.0 0.0]);
    % zlim([0.0  2.5]);
    xlabel("X-axis");
    ylabel("Y-axis");
    zlabel("Z-axis");
    R = g(1:3, 1:3);  % Rotation matrix
    t = g(1:3, 4);    % Translation vector
    
    % Define unit vectors for frame axes
    X = 0.25*R(:,1); % X-axis (red)
    Y = 0.25*R(:,2); % Y-axis (green)
    Z = 0.25*R(:,3); % Z-axis (blue)

    % quiver3(0, 0, 0, 0.25, 0, 0, 'k', 'LineWidth', 1); % Global X (black)
    % quiver3(0, 0, 0, 0, 0.25, 0, 'k', 'LineWidth', 1); % Global Y (black)
    % quiver3(0, 0, 0, 0, 0, 0.25, 'k', 'LineWidth', 1); % Global Z (black)
    
    % Plot the transformed frame
    % quiver3(t(1), t(2), t(3), X(1), X(2), X(3), 'r', 'LineWidth', 2, 'MaxHeadSize', 0.5); % X-axis
    % quiver3(t(1), t(2), t(3), Y(1), Y(2), Y(3), 'g', 'LineWidth', 2, 'MaxHeadSize', 0.5); % Y-axis
    % quiver3(t(1), t(2), t(3), Z(1), Z(2), Z(3), 'b', 'LineWidth', 2, 'MaxHeadSize', 0.5); % Z-axis
    
    % Labels
    timestamp=(k)*prop.dt ;
    dis = 0.8;
    if k == 800
        dis = 1.3;
    end
    text(t(1) + dis*X(1), t(2) + dis*X(2), t(3) + dis*X(3), "t="+timestamp+"s", 'Color', 'black', 'FontSize', 16, 'FontWeight', 'bold');
    % text(t(1) + X(1), t(2) + X(2), t(3) + X(3), 'X', 'Color', 'r', 'FontSize', 6, 'FontWeight', 'bold');
    % text(t(1) + Y(1), t(2) + Y(2), t(3) + Y(3), 'Y', 'Color', 'g', 'FontSize', 6, 'FontWeight', 'bold');
    % text(t(1) + Z(1), t(2) + Z(2), t(3) + Z(3), 'Z', 'Color', 'b', 'FontSize', 6, 'FontWeight', 'bold');
    hold on;
    % plot3([-.1, .1], [0, 0], [0, 0], 'k', 'LineWidth', 2);  % Ground line
    % hold on;
    % Slanted hatch marks
    % x_ticks = -1:0.3:1;
    % for i = 1:length(x_ticks)
    %     % Slanted line in X-Z plane (Y = 0)
    %     plot3([0.1*x_ticks(i), 0.1*x_ticks(i) + 0.02], [0, 0], [0, -0.05], 'k'); hold on;
    % end

    x_ground = [-.1, .1, .1, -.1];
    y_ground = [-.1, -.1, .1, .1];
    z_ground = [0, 0, 0, 0];  % Flat ground at z = 0

    % Plot ground plane
    patch(x_ground, y_ground, z_ground, [0.8 0.8 0.8], 'FaceAlpha', 0.8, 'EdgeColor', 'none');

    % hold off;
    if prop.video==1
        hold off
    else 
        hold on;
    end
    set(gca,'fontsize',20)
    % view([0, -1, 0]);
    % title("t="+timestamp+"s", 'FontSize', 24)
    
        % Ground line at z = 0 (along X-axis)
    
    
    title("Medium Disturbance (middle) ", 'FontSize', 24)
    grid on;
    % legend(["Rollout","Reference"])
    % view(0,0)
    if prop.video==1
    M(i) = getframe(gcf);  % Capture the frame for animation
    writeVideo(writerObj, M(i));
    end
end
% points = FK(X_sim(1, 1:prop.ndof)', prop);
% plot(points(1, :), points(3, :), 'LineWidth', 150*prop.r,'Color','g'); 
% points = FK(X_sim(1, 1:prop.ndof)', prop);
% plot(points(1, :), points(3, :), 'LineWidth', 150*prop.r,"Color",'g'); 
%     hold on;
if prop.video==1
close(writerObj);
end

end