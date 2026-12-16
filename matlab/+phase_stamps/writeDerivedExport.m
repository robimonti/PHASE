function result = writeDerivedExport(workDir, sourceName, series, kind, metadataField, metadataValue, newName)
%WRITEDERIVEDEXPORT Write a new PSI export derived from an existing one.
%   RESULT = phase_stamps.writeDerivedExport(WORKDIR, SOURCENAME, SERIES,
%   KIND, METADATAFIELD, METADATAVALUE) writes SERIES as
%   WORKDIR/EXPORT/<SOURCENAME>_<KIND>NN.xlsx/.csv (NN = first free
%   number) and <name>_series.json; the source's _geometry.csv, if any, is
%   copied as <name>_geometry.csv. The JSON copies the metadata of the
%   source export and adds METADATAVALUE under METADATAFIELD, with the
%   source name and the creation time. The source export is never
%   modified. The new files are then published to the project exports, if
%   WORKDIR belongs to a PHASE project.
%
%   RESULT = phase_stamps.writeDerivedExport(..., NEWNAME) uses NEWNAME
%   (letters, digits, '_' and '-') instead of <SOURCENAME>_<KIND>NN.
%
%   RESULT has the fields name, xlsx, csv, json and published (project
%   folder or '').
%
%   Used by phase_stamps.createReferencedExport and
%   phase_stamps.createUnwrapCorrectedExport.
%
%   See also phase_stamps.writeSeriesExport, phase_stamps.seriesMetadata.

exportFolder = fullfile(workDir,'EXPORT');
if nargin >= 7 && strlength(string(newName)) > 0
    newName = char(string(newName));
    if isempty(regexp(newName,'^[A-Za-z0-9_-]+$','once'))
        error('PHASE:DerivedExportName','Invalid export name: %s',newName);
    end
    if exist(fullfile(exportFolder,[newName '.csv']),'file') || ...
            exist(fullfile(exportFolder,[newName '.xlsx']),'file')
        error('PHASE:DerivedExportName','An export named %s already exists.',newName);
    end
else
    k = 1;
    while isfile(fullfile(exportFolder,sprintf('%s_%s%02d.csv',sourceName,kind,k))) || ...
            isfile(fullfile(exportFolder,sprintf('%s_%s%02d.xlsx',sourceName,kind,k)))
        k = k + 1;
    end
    newName = sprintf('%s_%s%02d',sourceName,kind,k);
end

metadata = phase_stamps.seriesMetadata(exportFolder,sourceName);
if ~isfield(series,'timeOrigin') && isfield(metadata,'timeOrigin')
    series.timeOrigin = metadata.timeOrigin;
end
paths = phase_stamps.writeSeriesExport(exportFolder,newName,series);

metadataValue.sourceExport = sourceName;
metadataValue.created = char(datetime('now','Format','yyyy-MM-dd''T''HH:mm:ss'));
metadata.(metadataField) = metadataValue;
jsonPath = fullfile(exportFolder,[newName '_series.json']);
% The points keep their positions, so the source geometry applies unchanged.
sourceGeometry = fullfile(exportFolder,[sourceName '_geometry.csv']);
if isfile(sourceGeometry)
    copyfile(sourceGeometry,fullfile(exportFolder,[newName '_geometry.csv']),'f');
    if isfield(metadata,'geometry') && isstruct(metadata.geometry)
        metadata.geometry.file = [newName '_geometry.csv'];
    end
end
phase_project.writeJson(jsonPath,metadata);

result = struct('name',newName,'xlsx',paths.xlsx,'csv',paths.csv, ...
    'json',jsonPath,'published','');
result.published = phase_stamps.publishExports(workDir);
end
