function app = PHASE_StaMPS(workDir)
%PHASE_STAMPS Launch the PHASE StaMPS PSI application on its own.
%   PHASE_StaMPS() opens the application for the current folder.
%   PHASE_StaMPS(WORKDIR) uses an ASC_*/DSC_* dataset folder, or asks for
%   one of the datasets when WORKDIR is a PHASE 7 project root.
%   APP = PHASE_StaMPS(...) returns the phase_stamps.App instance.
%
% The hub (PHASE_Hub) is the normal entry point. The interface is
% HTML/CSS/JavaScript; all filesystem and StaMPS operations are in the
% +phase_stamps package.

addpath(fileparts(mfilename('fullpath')));
if nargin < 1 || isempty(workDir)
    workDir = pwd;
end
workDir = char(string(workDir));
if ~isfolder(workDir)
    error('PHASE_StaMPS:workDirMissing', ...
        'StaMPS processing folder does not exist: %s',workDir);
end
if phase_project.isInsideInstallation(workDir)
    error('PHASE_StaMPS:workDirInInstallation', ...
        ['%s is inside the PHASE installation, which updates replace. ', ...
         'Open a dataset folder of a PHASE project instead.'],workDir);
end
if isfile(fullfile(workDir,'phase-project.json'))
    [~,projectPaths] = phase_project.open(workDir);
    datasets = [dir(fullfile(projectPaths.stamps,'ASC_*')); ...
        dir(fullfile(projectPaths.stamps,'DSC_*')); ...
        dir(fullfile(projectPaths.stamps,'DES_*'))];
    datasets = datasets([datasets.isdir]);
    if isempty(datasets)
        error('PHASE_StaMPS:datasetMissing', ...
            'No StaMPS dataset exists yet in %s.',projectPaths.stamps);
    elseif numel(datasets) == 1
        workDir = fullfile(projectPaths.stamps,datasets(1).name);
    else
        selected = uigetdir(projectPaths.stamps,'Select a StaMPS dataset');
        if isequal(selected,0), app = []; return; end
        selected = char(java.io.File(selected).getCanonicalPath());
        valid = cellfun(@(name) fullfile(projectPaths.stamps,name), ...
            {datasets.name},'UniformOutput',false);
        if ispc
            isValid = any(strcmpi(selected,valid));
        else
            isValid = any(strcmp(selected,valid));
        end
        if ~isValid
            error('PHASE_StaMPS:invalidDatasetSelection', ...
                'Select one of the StaMPS datasets in %s.',projectPaths.stamps);
        end
        workDir = selected;
    end
end

app = phase_stamps.App(workDir, phase_project.installationRoot());
if nargout == 0
    clear app
end
end
