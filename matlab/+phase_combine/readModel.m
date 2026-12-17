function model = readModel(outputFolder)
%READMODEL Read the results of a Displacement Modeling run for combination.
%   MODEL = phase_combine.readModel(OUTPUTFOLDER) loads
%   OUTPUTFOLDER/files/mat/modelSeries.mat, written by PHASE Model 7.6 and
%   later, and returns its contents plus the fields folder, name (output
%   folder name), project (project folder name, or '') and label
%   ("<project> · <output> · <orbit>").
%
%   Errors PHASE_Combine:modelMissing for runs of earlier versions (rerun
%   the model) and PHASE_Combine:noGeometry when the run has no
%   line-of-sight geometry.
outputFolder = char(string(outputFolder));
file = fullfile(outputFolder,'files','mat','modelSeries.mat');
if ~isfile(file)
    error('PHASE_Combine:modelMissing', ...
        ['%s has no files/mat/modelSeries.mat. Run Displacement Modeling of ' ...
         'PHASE 7.6 or later on this dataset again.'],outputFolder);
end
loaded = load(file,'modelSeries');
model = loaded.modelSeries;
model.folder = outputFolder;
% Keep factors separate from the compact model-series metadata on disk.
if isfield(model, 'covarianceFile')
    covariancePath = fullfile(outputFolder, 'files', 'mat', model.covarianceFile);
    if isfile(covariancePath)
        factors = load(covariancePath, 'predictionCovariance');
        model.covariance = factors.predictionCovariance;
    end
end
if ~isfield(model, 'lookSideVerified')
    model.lookSideVerified = false;
end
[parent,model.name] = fileparts(outputFolder);
model.project = '';
try
    root = phase_project.findRoot(parent);
    if ~isempty(root), [~,model.project] = fileparts(root); end
catch
end
if isempty(model.orbit) || all(~isfinite(model.incidenceDeg)) || ~isfinite(model.headingDeg)
    error('PHASE_Combine:noGeometry', ...
        ['%s has no line-of-sight geometry: its PSI export has no _geometry.csv ' ...
         'and its StaMPS folder was not found.'],outputFolder);
end
model.label = strjoin(cellstr(string({model.project,model.name,model.orbit})),' · ');
model.label = regexprep(model.label,'^ · ','');
end
