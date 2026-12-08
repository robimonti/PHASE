function root = installationRoot()
%INSTALLATIONROOT Canonical folder of the installed PHASE engine.
%   ROOT = phase_project.installationRoot() returns the folder that contains
%   the +phase_project package, independently of any open project.

root = fileparts(fileparts(mfilename('fullpath')));
root = char(java.io.File(root).getCanonicalPath());
end
