function projectRoot = chooseProject(projectRoot, moduleName)
%CHOOSEPROJECT Project folder for a module opened on its own.
%   PROJECTROOT = phase_project.chooseProject(PROJECTROOT, MODULENAME)
%   validates PROJECTROOT and returns its canonical path. When PROJECTROOT
%   is empty, a folder dialog asks for a project; '' is returned if the
%   user cancels. Without a desktop (matlab -batch) a project is required.
%
%   Errors with PHASE:ProjectMissing for a folder without phase-project.json
%   and PHASE:ProjectInsideInstallation for a project inside the PHASE
%   installation, whose content is replaced by updates.
%
%   See also phase_project.open, phase_project.isInsideInstallation.

if nargin < 1, projectRoot = ''; end
if nargin < 2 || isempty(moduleName), moduleName = 'PHASE'; end
projectRoot = strtrim(char(string(projectRoot)));
if isempty(projectRoot)
    if ~usejava('desktop')
        error('PHASE:ProjectRequired', ...
            ['%s needs a PHASE project: pass its folder, or open the ', ...
             'project in PHASE_Hub.'],moduleName);
    end
    selected = uigetdir(pwd,sprintf('%s: select a PHASE project folder',moduleName));
    if isequal(selected,0)
        projectRoot = '';
        return
    end
    projectRoot = selected;
end
projectRoot = char(java.io.File(projectRoot).getCanonicalPath());
phase_project.open(projectRoot);
if phase_project.isInsideInstallation(projectRoot)
    error('PHASE:ProjectInsideInstallation', ...
        ['The project %s is inside the PHASE installation, which updates ', ...
         'replace. Move it to another folder first.'],projectRoot);
end
end
