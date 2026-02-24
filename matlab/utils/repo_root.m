function root = repo_root()
%REPO_ROOT Return repository root path.
this_dir = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(this_dir));
end
