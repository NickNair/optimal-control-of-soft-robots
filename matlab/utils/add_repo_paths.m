function add_repo_paths()
%ADD_REPO_PATHS Add repo MATLAB paths for scripts, controllers, and models.
root = repo_root();
addpath(fullfile(root, 'matlab', 'utils'));
addpath(fullfile(root, 'matlab', 'scripts'));
addpath(fullfile(root, 'matlab', 'experiments'));
addpath(fullfile(root, 'matlab', 'controllers'));
addpath(genpath(fullfile(root, 'matlab', 'models')));
end
