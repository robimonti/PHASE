function model = readModel(outputFolder,metadataOnly)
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
if nargin < 2, metadataOnly = false; end
outputFolder = char(java.io.File(char(string(outputFolder))).getCanonicalPath());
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
    if isfile(covariancePath) && metadataOnly
        % The compact record stores the expected size. Validate the actual
        % factors on Run, avoiding large HDF5 reads while browsing results.
        model.covariance = struct('sampleCount',numel(model.displacement));
    elseif isfile(covariancePath)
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
if ~metadataOnly && (isempty(model.orbit) || all(~isfinite(model.incidenceDeg)) || ~isfinite(model.headingDeg))
    error('PHASE_Combine:noGeometry', ...
        ['%s has no line-of-sight geometry: its PSI export has no _geometry.csv ' ...
         'and its StaMPS folder was not found.'],outputFolder);
end
model.label = strjoin(cellstr(string({model.project,model.name,model.orbit})),' · ');
model.label = regexprep(model.label,'^ · ','');
fileInfo = dir(file);
model.runDate = datetime(fileInfo.datenum,'ConvertFrom','datenum');
if isfield(model,'createdAt'), model.runDate = model.createdAt; end
if ~isfield(model,'referenceArea') && ~all(isfinite(model.referenceLonLat)) && isfile(model.sourceExport)
    [model.referenceLonLat,model.referenceRadius,model.referenceArea] = ...
        phase_model.exportReference(model.sourceExport);
end
if ~isfield(model,'track') && isfile(model.sourceExport)
    model.track = phase_model.exportTrack(model.sourceExport);
end
if isfield(model,'track') && ~isempty(model.track)
    model.label = sprintf('%s · %s · %s',model.track,model.name,model.orbit);
end
if metadataOnly
    model = rmfield(model,intersect(fieldnames(model),{'displacement','std','lonlat'}));
    if isfield(model,'covariance') && isfield(model.covariance,'sampleCount')
        model.covariance = struct('sampleCount',model.covariance.sampleCount);
    end
end
end
