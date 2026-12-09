function runtime = runtime(projectRoot)
%RUNTIME Paths of a project together with the installed code it uses.
%   R = phase_project.runtime(PROJECTROOT) validates the project and returns:
%     project, paths     - as returned by phase_project.open;
%     installation       - engine folder (phase_project.installationRoot);
%     preprocessingCode, modelCode, pythonScripts, snapGraphs, geoSplinter
%                        - code folders inside the installation.

[project,p] = phase_project.open(projectRoot);
installation = phase_project.installationRoot();
runtime = struct();
runtime.project = project;
runtime.paths = p;
runtime.installation = installation;
runtime.preprocessingCode = fullfile(installation,'matlab','+phase_preprocessing');
runtime.modelCode = fullfile(installation,'matlab','+phase_model');
runtime.pythonScripts = fullfile(installation,'python','scripts');
runtime.snapGraphs = fullfile(installation,'python','snap2stamps','graphs');
runtime.geoSplinter = fullfile(installation,'bin','geoSplinter');
end
