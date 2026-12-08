function folder=figureFolder(dataFolder)
%FIGUREFOLDER Folder receiving the figures of a run.
%   FOLDER = phase_model_beta.figureFolder(DATAFOLDER) returns the run-level
%   'figures' folder for the files/customModel and files/residualDiagnostics
%   data folders, and DATAFOLDER/figures otherwise. The folder is created
%   if needed.
[parent,name]=fileparts(dataFolder);
[runRoot,parentName]=fileparts(parent);
if strcmp(parentName,'files') && ismember(name,{'customModel','residualDiagnostics'})
    folder=fullfile(runRoot,'figures');
else
    folder=fullfile(dataFolder,'figures');
end
if ~isfolder(folder),mkdir(folder);end
end
