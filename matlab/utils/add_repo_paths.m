function add_repo_paths(model)
%ADD_REPO_PATHS Put the shared MATLAB folders and ONE robot model on the path.
%
%   add_repo_paths('SIP')   % soft inverted pendulum
%   add_repo_paths('RSIP')  % rigid joint + soft link (Franka/cable experiment)
%   add_repo_paths()        % shared folders only (scripts that only read CSV data)
%
%   Available models: SIP, RSIP, CDM, ClosedSIP, SoftFuruta, SoftRigid.
%
%   Every model folder defines functions with the same names (FK, computeK,
%   computeD, plot_robot, ...), so only one model may be on the path at a time.
%   Any previously added model folder is removed first.

root = repo_root();
addpath(fullfile(root, 'matlab', 'utils'));
addpath(fullfile(root, 'matlab', 'scripts'));
addpath(fullfile(root, 'matlab', 'experiments'));
addpath(fullfile(root, 'matlab', 'controllers'));

models_dir = fullfile(root, 'matlab', 'models');

% Remove any model folders added earlier in this MATLAB session.
current = strsplit(path, pathsep);
stale = current(startsWith(current, models_dir));
if ~isempty(stale)
    rmpath(stale{:});
end

if nargin < 1 || isempty(model)
    return;
end

model_dir = fullfile(models_dir, model);
if ~exist(model_dir, 'dir')
    listing = dir(models_dir);
    names = {listing([listing.isdir] & ~startsWith({listing.name}, '.')).name};
    error('add_repo_paths:unknownModel', 'Unknown model "%s". Available: %s', ...
        model, strjoin(names, ', '));
end
addpath(genpath(model_dir));
end
