function root = installationRoot()
%INSTALLATIONROOT Canonical folder of the installed PHASE engine.
%   ROOT = phase_project.installationRoot() returns the folder that contains
%   PHASE_Hub.m (two levels above this package, which lives in matlab/),
%   independently of any open project.

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
root = char(java.io.File(root).getCanonicalPath());
end
