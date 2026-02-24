function p = data_path(varargin)
%DATA_PATH Build an absolute path under the data directory.
root = repo_root();
if nargin == 0
    p = fullfile(root, 'data');
    return;
end
p = fullfile(root, 'data', varargin{:});
parent = fileparts(p);
if ~exist(parent, 'dir')
    mkdir(parent);
end
end
