function app = PHASE_Model(projectRoot)
%PHASE_MODEL Launch the PHASE Displacement Modeling application on its own.
%   PHASE_Model() asks for a PHASE 7 project folder.
%   PHASE_Model(PROJECTROOT) opens the PHASE 7 project in PROJECTROOT.
%   APP = PHASE_Model(...) returns the phase_model.App instance.
%
% The hub (PHASE_Hub) is the normal entry point; it embeds the same
% application. Processing runs in +phase_model/ProcessingEngine.m.

addpath(fileparts(mfilename('fullpath')));
rootDir = phase_project.installationRoot();
if nargin < 1, projectRoot = ''; end
% Settings and results never go into the installation: updates replace it.
projectRoot = phase_project.chooseProject(projectRoot,'PHASE Model');
if isempty(projectRoot), app = []; return; end
previousDir = pwd;
restoreDir = onCleanup(@() restoreFolder(previousDir)); %#ok<NASGU>
cd(rootDir);
phase_project.open(projectRoot);
app = phase_model.App(rootDir,projectRoot);
if nargout == 0, clear app; end
end

function restoreFolder(folder)
try
    if isfolder(folder), cd(folder); end
catch
end
end
