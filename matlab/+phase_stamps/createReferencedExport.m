function result = createReferencedExport(workDir, exportName, area, options)
%CREATEREFERENCEDEXPORT Write a copy of a PSI export with a new reference.
%   RESULT = phase_stamps.createReferencedExport(WORKDIR, EXPORTNAME, AREA)
%   reads WORKDIR/EXPORT/EXPORTNAME.csv (or .xlsx), refers it to AREA with
%   phase_stamps.rereference and writes EXPORTNAME_refNN.xlsx/.csv with
%   EXPORTNAME_refNN_series.json next to it (NN = first free number). The
%   original export is never modified. The new files are then published to
%   the project exports folder, if WORKDIR belongs to a PHASE project.
%
%   RESULT = phase_stamps.createReferencedExport(..., OPTIONS) passes
%   OPTIONS to phase_stamps.rereference; OPTIONS.name sets the new export
%   name instead of EXPORTNAME_refNN.
%
%   RESULT has the fields name, xlsx, csv, json, published (project folder
%   or '') and info (from phase_stamps.rereference).
%
%   See also phase_stamps.rereference, phase_stamps.writeSeriesExport.

if nargin < 4 || isempty(options), options = struct(); end
exportFolder = fullfile(workDir,'EXPORT');
source = phase_stamps.seriesExportPath(exportFolder,exportName);
series = phase_stamps.readSeriesExport(source);
[referenced, info] = phase_stamps.rereference(series,area,options);

if isfield(options,'name') && strlength(string(options.name)) > 0
    newName = char(string(options.name));
    if isempty(regexp(newName,'^[A-Za-z0-9_-]+$','once'))
        error('PHASE:ReferenceExportName','Invalid export name: %s',newName);
    end
else
    k = 1;
    while isfile(fullfile(exportFolder,sprintf('%s_ref%02d.csv',exportName,k))) || ...
            isfile(fullfile(exportFolder,sprintf('%s_ref%02d.xlsx',exportName,k)))
        k = k + 1;
    end
    newName = sprintf('%s_ref%02d',exportName,k);
end
if strcmp(newName,exportName)
    error('PHASE:ReferenceExportName','The re-referenced export cannot replace the original export.');
end

paths = phase_stamps.writeSeriesExport(exportFolder,newName,referenced);

metadata = struct();
sourceMetadata = fullfile(exportFolder,[exportName '_series.json']);
if isfile(sourceMetadata)
    try
        metadata = jsondecode(fileread(sourceMetadata));
    catch
        metadata = struct();
    end
end
reference = struct();
reference.sourceExport = exportName;
reference.created = char(datetime('now','Format','yyyy-MM-dd''T''HH:mm:ss'));
reference.area = area;
reference.pointCount = info.pointCount;
reference.excludedCount = info.excludedCount;
reference.velocityShiftMmPerYear = info.velocityShift;
reference.velocityDispersionMmPerYear = info.velocityDispersion;
reference.seriesVelocityMmPerYear = info.seriesVelocity;
reference.annualAmplitudeMm = info.annualAmplitude;
reference.timeDays = series.timeDays(:)';
reference.referenceSeriesMm = info.referenceSeries(:)';
reference.referenceStdOfMeanMm = info.referenceStdOfMean(:)';
reference.note = ['Displacements and velocities minus the mean of the PS in the area. ' ...
    'referenceStdOfMeanMm assumes independent PS and is a lower bound; ' ...
    'it is common to every point.'];
reference.warnings = info.warnings;
metadata.reference = reference;
jsonPath = fullfile(exportFolder,[newName '_series.json']);
phase_project.writeJson(jsonPath,metadata);

result = struct('name',newName,'xlsx',paths.xlsx,'csv',paths.csv, ...
    'json',jsonPath,'published','','info',info);
result.published = phase_stamps.publishExports(workDir);
end
