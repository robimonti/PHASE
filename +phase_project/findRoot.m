function root = findRoot(folder)
%FINDROOT Find the PHASE project that contains a folder.
%   ROOT = phase_project.findRoot(FOLDER) walks up from FOLDER until it
%   finds phase-project.json and returns that canonical project root.
%   The manifest is validated with phase_project.open.
%
%   Returns '' when FOLDER is empty or no enclosing project exists, so it
%   can be used to tell PHASE 7 projects apart from legacy workspaces.

root = '';
folder = char(string(folder));
if isempty(folder), return; end
candidate = char(java.io.File(folder).getCanonicalPath());
while true
    if isfile(fullfile(candidate,'phase-project.json'))
        phase_project.open(candidate);
        root = candidate;
        return
    end
    parent = fileparts(candidate);
    if strcmp(parent,candidate), return; end
    candidate = parent;
end
end
