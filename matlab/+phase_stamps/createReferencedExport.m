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
%   or '') and info (from phase_stamps.rereference). The JSON field
%   "reference" records the area, the PS used, the subtracted velocity and
%   the mean reference series with its standard deviation.
%
%   See also phase_stamps.rereference, phase_stamps.writeDerivedExport.

if nargin < 4 || isempty(options), options = struct(); end
exportFolder = fullfile(workDir,'EXPORT');
series = phase_project.readSeriesExport(phase_stamps.seriesExportPath(exportFolder,exportName));
[referenced, info] = phase_stamps.rereference(series,area,options);

newName = '';
if isfield(options,'name'), newName = options.name; end
if strcmp(char(string(newName)),exportName)
    error('PHASE:DerivedExportName','The re-referenced export cannot replace the original export.');
end

reference = struct();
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

result = phase_stamps.writeDerivedExport(workDir,exportName,referenced, ...
    'ref','reference',reference,newName);
result.info = info;
end
