function folder = findStaMPSInstallation(cfg, workDir)
%FINDSTAMPSINSTALLATION Find a StaMPS installation for a dataset.
%   FOLDER = phase_stamps_beta.findStaMPSInstallation(CFG, WORKDIR) checks
%   the configured folder, then StaMPS folders beside the PHASE
%   installation, the project and the dataset. Returns the first folder
%   containing matlab/stamps.m and matlab/setparm.m, or ''.

candidates = {};
if isfield(cfg,'installation_folder') && ~isempty(cfg.installation_folder)
    candidates{end+1} = cfg.installation_folder;
end
installation = phase_project.installationRoot();
candidates{end+1} = fullfile(installation,'StaMPS');
candidates{end+1} = fullfile(fileparts(installation),'StaMPS');
if isfield(cfg,'project_path') && ~isempty(cfg.project_path)
    candidates{end+1} = fullfile(cfg.project_path,'StaMPS');
    candidates{end+1} = fullfile(cfg.project_path,'engine','StaMPS');
end

candidates = [candidates, { ...
    fullfile(workDir,'StaMPS'), ...
    fullfile(workDir,'..','StaMPS'), ...
    fullfile(workDir,'..','engine','StaMPS'), ...
    fullfile(workDir,'..','..','StaMPS'), ...
    fullfile(workDir,'..','..','engine','StaMPS')}];

folder = '';
visited = {};
for k = 1:numel(candidates)
    candidate = canonicalPath(candidates{k});
    if any(samePath(candidate,visited))
        continue
    end
    visited{end+1} = candidate; %#ok<AGROW>
    if isStaMPSRoot(candidate)
        folder = candidate;
        return
    end
end
end

function tf = isStaMPSRoot(folder)
%ISSTAMPSROOT True if FOLDER looks like a StaMPS installation.
tf = isfolder(folder) && ...
    isfile(fullfile(folder,'matlab','stamps.m')) && ...
    isfile(fullfile(folder,'matlab','setparm.m'));
end

function pathValue = canonicalPath(pathValue)
%CANONICALPATH Absolute canonical path, or the input if it cannot be resolved.
pathValue = char(string(pathValue));
try
    pathValue = char(java.io.File(pathValue).getCanonicalPath());
catch
end
end

function matches = samePath(candidate,visited)
%SAMEPATH Which VISITED paths equal CANDIDATE (case-insensitive on Windows).
matches = false(size(visited));
for k = 1:numel(visited)
    if ispc
        matches(k) = strcmpi(candidate,visited{k});
    else
        matches(k) = strcmp(candidate,visited{k});
    end
end
end
