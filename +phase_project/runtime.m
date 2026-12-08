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
runtime.preprocessingCode = fullfile(installation,'PHASE_Preprocessing');
runtime.modelCode = fullfile(installation,'+phase_model_beta');
runtime.pythonScripts = fullfile(installation,'pythonScripts');
runtime.snapGraphs = fullfile(installation,'PHASE_Preprocessing', ...
    'snap2stamps','graphs');
runtime.geoSplinter = fullfile(installation,'geoSplinter');
end
