function app = PHASE_Model(projectRoot)
%PHASE_MODEL Launch the PHASE Displacement Modeling application on its own.
%   PHASE_Model() opens the application without a project.
%   PHASE_Model(PROJECTROOT) opens the PHASE 7 project in PROJECTROOT.
%   APP = PHASE_Model(...) returns the phase_model.App instance.
%
% The hub (PHASE_Hub) is the normal entry point; it embeds the same
% application. Processing runs in +phase_model/ProcessingEngine.m.

addpath(fileparts(mfilename('fullpath')));
rootDir = phase_project.installationRoot();
previousDir = pwd;
restoreDir = onCleanup(@() restoreFolder(previousDir)); %#ok<NASGU>
cd(rootDir);
if nargin < 1 || isempty(projectRoot)
    app = phase_model.App(rootDir);
else
    phase_project.open(projectRoot);
    app = phase_model.App(rootDir,projectRoot);
end
if nargout == 0, clear app; end
end

function restoreFolder(folder)
try
    if isfolder(folder), cd(folder); end
catch
end
end
