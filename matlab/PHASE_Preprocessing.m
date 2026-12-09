function app = PHASE_Preprocessing(projectRoot)
%PHASE_PREPROCESSING Launch the PHASE Preprocessing application on its own.
%   PHASE_Preprocessing() asks for a PHASE 7 project folder.
%   PHASE_Preprocessing(PROJECTROOT) opens the PHASE 7 project in PROJECTROOT.
%   APP = PHASE_Preprocessing(...) returns the phase_preprocessing.App instance.
%
% The hub (PHASE_Hub) is the normal entry point. With a project, code stays
% in the installation while data and generated SNAP/StaMPS files remain in
% the project.

addpath(fileparts(mfilename('fullpath')));
rootDir = phase_project.installationRoot();
if nargin < 1, projectRoot = ''; end
% Data never goes into the installation: updates replace that folder.
projectRoot = phase_project.chooseProject(projectRoot,'PHASE Preprocessing');
if isempty(projectRoot), app = []; return; end
phase_project.open(projectRoot);
app = phase_preprocessing.App(rootDir,projectRoot);
if nargout == 0, clear app; end
end
