% Define parameter grid
clear;clc;close all;
utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths;

m_vals = linspace(1, 9, 9);
inv_k_vals = logspace(log10(0.1), log10(100), 20);
k_vals = 1 ./ inv_k_vals;

% Folders for each controller
controllers = {'DDP', 'PFL', 'NPFL'};
base_path = ''; % change this to your root path if needed

% Preallocate result table
results = [];

% Metrics function
compute_metrics = @(X, U) struct( ...
    'success', ~(all(X(:)==0) && all(U(:)==0)), ...
    'settling_time', find(vecnorm(X - 0, 2, 2) < 1e-2, 1, 'first'), ...
    'steady_state_error', norm(X(end, :)) ...
);

% Loop through all combinations
for c = 1:length(controllers)
    controller = controllers{c};
    for i = 1:length(m_vals)
        m = m_vals(i);
        for j = 1:length(k_vals)
            k = k_vals(j);
            % Construct filename
            if controller=="DDP"
                filename = fullfile('DDP', "sim_m_"+m+"_k_"+k+".mat");
            elseif controller=="NPFL"
                filename = fullfile('NPFL', "sim_npfl_m_"+m+"_k_"+k+".mat");
            elseif controller=="PFL"
                filename = fullfile('PFL', "sim_pfl_m_"+m+"_k_"+k+".mat");
            end
            data_file = data_path(fullfile('comparison_data', filename));
            if isfile(data_file)
                data = load(data_file);
                X_sim = data.X_sim;
                U_sim = data.U_sim;

                % Compute metrics
                if all(X_sim(end,:) == 0) && all(U_sim(end,:) == 0)
                    disp(controller)
                    disp(m)
                    disp(k)
                    success = false;
                    settling_time = NaN;
                    steady_state_error = NaN;
                else
                    err = vecnorm(X_sim, 2, 2);
                    threshold = 1e-2;
                    below_thresh = find(err < threshold, 1);
                    % settling_time = ifelse(isempty(below_thresh), NaN, below_thresh);
                    if isempty(below_thresh)
                        success = false;
                        settling_time = NaN;
                    else
                        success = true;
                        settling_time = below_thresh;
                    end
                    steady_state_error = norm(X_sim(end, :));
                end

                % Append to results
                results(end+1).controller = controller;
                results(end).m = m;
                results(end).k = k;
                results(end).success = success;
                results(end).settling_time = settling_time;
                results(end).steady_state_error = steady_state_error;
            end
        end
    end
end

% Convert to table
results_table = struct2table(results);

% Display
disp(results_table);
