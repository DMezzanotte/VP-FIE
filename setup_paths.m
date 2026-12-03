function setup_paths()
%SETUP_PATHS Add the source and example folders to the MATLAB path.
%   Run this function once from the repository root (or from any folder
%   after adding the root to the path) before using the codes.

    root = fileparts(mfilename('fullpath'));
    addpath(root);
    addpath(genpath(fullfile(root,'src')));
    addpath(genpath(fullfile(root,'examples')));
    addpath(fullfile(root,'tests'));

end
