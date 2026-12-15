function messages = prepareRuntime(cfg)
%PREPARERUNTIME Set up StaMPS and TRAIN in the current MATLAB session.
%   MESSAGES = phase_stamps.prepareRuntime(CFG) checks the StaMPS
%   installation, adds it to the MATLAB path, puts its native tools on the
%   system PATH, repairs Triangle on Windows and adds TRAIN when found
%   beside StaMPS or in the project. A missing TRAIN is an error only when
%   the TRAIN correction is enabled.

report = phase_stamps.inspectStaMPSInstallation( ...
    cfg.installation_folder,ispc);
if ~report.ok
    error('PHASE_StaMPS:incompleteStaMPSRuntime','%s', ...
        strjoin(report.errors,newline));
end

stampsRoot = canonicalPath(cfg.installation_folder);
addpath(genpath(stampsRoot));
triangleMessages = phase_stamps.ensureWindowsTriangleRuntime(stampsRoot);

binPaths = { ...
    fullfile(stampsRoot,'bin'), ...
    fullfile(stampsRoot,'external','triangle','bin'), ...
    fullfile(stampsRoot,'external','snaphu','bin'), ...
    fullfile(stampsRoot,'external','gawk','bin')};
currentPath = strsplit(getenv('PATH'),pathsep);
for k = 1:numel(binPaths)
    if isfolder(binPaths{k}) && ~any(pathMatches(binPaths{k},currentPath))
        setenv('PATH',[binPaths{k} pathsep getenv('PATH')]);
        currentPath{end+1} = binPaths{k}; %#ok<AGROW>
    end
end

entryPoints = {'stamps','setparm','ps_load_initial'};
unresolved = {};
for k = 1:numel(entryPoints)
    if isempty(which(entryPoints{k}))
        unresolved{end+1} = entryPoints{k}; %#ok<AGROW>
    end
end
if ~isempty(unresolved)
    error('PHASE_StaMPS:unresolvedStaMPSRuntime', ...
        'StaMPS was found but MATLAB cannot resolve: %s.', ...
        strjoin(unresolved,', '));
end

messages = {['StaMPS runtime ready: ' stampsRoot]};
messages = [messages triangleMessages];
trainRoot = findTrainRoot(cfg,stampsRoot);
if ~isempty(trainRoot)
    trainMatlab = fullfile(trainRoot,'matlab');
    if isfolder(trainMatlab)
        addpath(trainRoot); % APS_CONFIG.sh lives at the TRAIN root.
        addpath(genpath(trainMatlab));
        if phase_stamps.repairTrainCompatibility(trainRoot)
            messages{end+1}='Corrected TRAIN stable-area mask (original retained as .phase-original).';
        end
        messages{end+1} = ['TRAIN runtime ready: ' trainRoot];
    end
elseif cfg.train_flag == 0 && strcmpi(strtrim(cfg.subtr_tropo),'y')
    error('PHASE_StaMPS:trainRuntimeMissing', ...
        ['TRAIN correction is enabled, but no TRAIN clone was found beside ', ...
         'StaMPS. Install a prepared TRAIN runtime or disable TRAIN.']);
end
end

function root = findTrainRoot(cfg,stampsRoot)
%FINDTRAINROOT Folder of a TRAIN installation, or ''.
candidates = {fullfile(fileparts(stampsRoot),'TRAIN')};
if isfield(cfg,'project_path') && ~isempty(cfg.project_path)
    candidates = [candidates, { ...
        fullfile(cfg.project_path,'TRAIN'), ...
        fullfile(cfg.project_path,'engine','TRAIN')}];
end
root = '';
for k = 1:numel(candidates)
    candidate = canonicalPath(candidates{k});
    if isfolder(fullfile(candidate,'matlab'))
        root = candidate;
        return
    end
end
end

function pathValue = canonicalPath(pathValue)
%CANONICALPATH Absolute canonical path, or the input if it cannot be resolved.
pathValue = char(string(pathValue));
try
    pathValue = char(java.io.File(pathValue).getCanonicalPath());
catch
end
end

function matches = pathMatches(candidate,paths)
%PATHMATCHES Which PATHS equal CANDIDATE (case-insensitive on Windows).
matches = false(size(paths));
for k = 1:numel(paths)
    if ispc
        matches(k) = strcmpi(candidate,paths{k});
    else
        matches(k) = strcmp(candidate,paths{k});
    end
end
end
