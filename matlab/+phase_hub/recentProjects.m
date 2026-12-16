function list = recentProjects(action, projectRoot, projectName)
%RECENTPROJECTS Projects opened recently in the PHASE hub.
%   LIST = phase_hub.recentProjects() returns the remembered projects,
%   most recent first, as a struct array with fields
%     name   - project name from phase-project.json
%     path   - project root folder
%     opened - when the hub last opened it (ISO 8601, local time)
%   Projects whose folder or phase-project.json no longer exists are left
%   out, so a moved or deleted project disappears from the list.
%
%   LIST = phase_hub.recentProjects('add', PROJECTROOT, PROJECTNAME) moves
%   the project to the top of the list, keeps the last 8 and returns the
%   new list.
%
%   The list is a MATLAB preference (group PHASE, name recentProjects),
%   stored per user in prefdir; no project data is written.

group = 'PHASE';
key = 'recentProjects';
limit = 8;
empty = struct('name',{},'path',{},'opened',{});

stored = empty;
if ispref(group,key)
    value = getpref(group,key);
    if isstruct(value) && all(isfield(value,{'name','path','opened'}))
        stored = value(:)';
    end
end

if nargin >= 1 && strcmp(action,'add')
    root = char(projectRoot);
    stored = stored(~strcmp({stored.path},root));
    entry = struct('name',char(string(projectName)),'path',root, ...
        'opened',char(datetime('now','Format','yyyy-MM-dd''T''HH:mm:ss')));
    stored = [entry stored];
    stored = stored(1:min(end,limit));
    setpref(group,key,stored);
end

keep = false(size(stored));
for k = 1:numel(stored)
    keep(k) = isfile(fullfile(stored(k).path,'phase-project.json'));
end
list = stored(keep);
if isempty(list), list = empty; end
end
