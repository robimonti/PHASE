function app = PHASE_Preprocessing(projectRoot)
%PHASE_PREPROCESSING Launch the PHASE Preprocessing application on its own.
%   PHASE_Preprocessing() opens the application on the installation folder.
%   PHASE_Preprocessing(PROJECTROOT) opens the PHASE 7 project in PROJECTROOT.
%   APP = PHASE_Preprocessing(...) returns the phase_preprocessing.App instance.
%
% The hub (PHASE_Hub) is the normal entry point. With a project, code stays
% in the installation while data and generated SNAP/StaMPS files remain in
% the project.

rootDir = fileparts(mfilename('fullpath'));
addpath(rootDir);
addpath(fullfile(rootDir, 'PHASE_Preprocessing'));
if nargin < 1 || isempty(projectRoot)
    projectRoot = rootDir;
else
    projectRoot = char(java.io.File(char(string(projectRoot))).getCanonicalPath());
    phase_project.open(projectRoot);
end
app = phase_preprocessing.App(rootDir,projectRoot);
if nargout == 0, clear app; end
end
