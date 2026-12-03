function p = results_path(subfolder,filename)
%RESULTS_PATH Full path of a file in results/<subfolder>/ (the folder is created if missing).
    folder = fullfile(fileparts(which('setup_paths')),'results',subfolder);
    if ~exist(folder,'dir'), mkdir(folder); end
    p = fullfile(folder,filename);
end
