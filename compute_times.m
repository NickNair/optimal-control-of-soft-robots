% ans =
% 
%    68.7124
% 
% ddp.endtime
% 
% ans =
% 
%    80.4257


% ans =
% 
%   200.9869
% 
% ddp.endtime
% 
% ans =
% 
%   215.7483


% Data for compute times
ndof = [2, 3, 4];  % Degrees of freedom
derivative_times = [67.1422, 90.0408, 200.9869];  % Derivative computation times
total_times = [78.5564, 99.2734, 215.7483];  % Total computation times

% Compute the remaining time after derivative computation
other_times = total_times - derivative_times;

% Create a stacked bar plot
figure;
bar(ndof, [derivative_times; other_times]', 'stacked');

% Labels and title
xlabel('Degrees of Freedom (ndof)');
ylabel('Time (seconds)');
title('Derivative and Total Compute Times for Different DOF');
legend('Derivative Time', 'Remaining Compute Time', 'Location', 'northwest');
grid on;




