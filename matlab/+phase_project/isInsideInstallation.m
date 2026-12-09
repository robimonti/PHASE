function inside = isInsideInstallation(pathValue)
%ISINSIDEINSTALLATION True if PATHVALUE is the PHASE installation or inside it.
%   INSIDE = phase_project.isInsideInstallation(PATHVALUE) compares
%   canonical paths (case-insensitively on Windows). Project data must not
%   live there: an update replaces the whole installation folder.

installation = phase_project.installationRoot();
candidate = char(java.io.File(char(string(pathValue))).getCanonicalPath());
if ispc
    installation = lower(installation);
    candidate = lower(candidate);
end
inside = strcmp(candidate,installation) || ...
    startsWith(candidate,[installation filesep]);
end
