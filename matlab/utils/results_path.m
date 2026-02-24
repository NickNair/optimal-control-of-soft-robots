function p = results_path(varargin)
%RESULTS_PATH Build an absolute path under the results directory.
root = repo_root();
if nargin == 0
    p = fullfile(root, 'results');
    return;
end
p = fullfile(root, 'results', varargin{:});
parent = fileparts(p);
if ~exist(parent, 'dir')
    mkdir(parent);
end
end
