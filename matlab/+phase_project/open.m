function [project, p] = open(projectRoot)
%OPEN Validate and read a PHASE project manifest.
%   [PROJECT, P] = phase_project.open(PROJECTROOT) reads phase-project.json
%   and returns its contents in PROJECT and the project paths in P.
%   Nothing in the project is modified.
%
%   Supported manifests are schema 1, 2 and 3 with their matching layouts
%   (phase-project-v1/v2/v3). Errors with PHASE:ProjectMissing when there is
%   no manifest and PHASE:ProjectManifestInvalid when it cannot be used.
%
%   See also phase_project.create, phase_project.paths.

p = phase_project.paths(projectRoot);
if ~isfile(p.manifest)
    error('PHASE:ProjectMissing','No phase-project.json in %s.',p.root);
end
try
    project = jsondecode(fileread(p.manifest));
catch ME
    error('PHASE:ProjectManifestInvalid', ...
        'Cannot read %s: %s',p.manifest,ME.message);
end
if ~isstruct(project) || ~isfield(project,'schemaVersion') || ...
        ~isfield(project,'id') || ~isfield(project,'name') || ...
        ~isfield(project,'layout') || ...
        ~(isequal(project.schemaVersion,1) && ...
          strcmp(char(string(project.layout)),'phase-project-v1') || ...
          isequal(project.schemaVersion,2) && ...
          strcmp(char(string(project.layout)),'phase-project-v2') || ...
          isequal(project.schemaVersion,3) && ...
          strcmp(char(string(project.layout)),'phase-project-v3'))
    error('PHASE:ProjectManifestInvalid', ...
        'Unsupported or incomplete PHASE project manifest: %s.',p.manifest);
end
end
