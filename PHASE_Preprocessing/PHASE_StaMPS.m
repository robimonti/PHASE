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

if nargin < 1 || isempty(workDir)
    workDir = pwd;
end
workDir = char(string(workDir));
if ~isfolder(workDir)
    error('PHASE_StaMPS:workDirMissing', ...
        'StaMPS processing folder does not exist: %s',workDir);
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

invocationDir = fileparts(mfilename('fullpath'));
launcherDir = resolveLauncherDir(invocationDir,workDir);
addpath(launcherDir);

app = phase_stamps.App(workDir, launcherDir);
if nargout == 0
    clear app
end
end

function launcherDir = resolveLauncherDir(invocationDir,workDir)
% A convenience copy of this launcher may live inside ASC_*/DSC_*. Resolve
% the canonical editable package/UI instead of expecting assets beside it.
candidates = { ...
    invocationDir, ...
    fullfile(invocationDir,'PHASE_Preprocessing'), ...
    fullfile(invocationDir,'..','PHASE_Preprocessing'), ...
    fullfile(workDir,'PHASE_Preprocessing'), ...
    fullfile(workDir,'..','PHASE_Preprocessing')};
packageFile = which('phase_stamps.App');
if ~isempty(packageFile)
    candidates{end+1} = fileparts(fileparts(packageFile));
end

for k = 1:numel(candidates)
    candidate = char(java.io.File(candidates{k}).getCanonicalPath());
    if isfile(fullfile(candidate,'+phase_stamps','App.m')) && ...
            isfile(fullfile(candidate,'phase_stamps_ui','index.html'))
        launcherDir = candidate;
        return
    end
end

error('PHASE_StaMPS:runtimeAssetsMissing', ...
    ['The PHASE StaMPS application files could not be found. Keep the complete ', ...
     'PHASE_Preprocessing/+phase_stamps and phase_stamps_ui folders ', ...
     'in the PHASE installation; copying only PHASE_StaMPS.m is optional.']);
end
