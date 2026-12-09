function paths = writeSeriesExport(exportFolder, exportName, series)
%WRITESERIESEXPORT Write a PSI displacement export (XLSX and CSV).
%   PATHS = phase_stamps.writeSeriesExport(EXPORTFOLDER, EXPORTNAME,
%   SERIES) writes EXPORTFOLDER/EXPORTNAME.xlsx and .csv in the layout
%   read by PHASE Model: row 2 holds the point header and, from column 5,
%   the epochs in days; each following row holds point number, lon, lat,
%   velocity (mm/year) and the displacements (mm).
%
%   SERIES fields: lon, lat, velocity (column vectors), timeDays (row
%   vector) and displacement (points x epochs); optional pointId (default
%   1..N). Existing files of the same name are replaced. PATHS has the
%   fields xlsx and csv.
%
%   See also phase_project.readSeriesExport, phase_stamps.runProcessing.

if ~isfolder(exportFolder), mkdir(exportFolder); end
lon = series.lon(:);
lat = series.lat(:);
vel = series.velocity(:);
timeDays = series.timeDays(:)';
displacement = series.displacement;
n = numel(lon);
if numel(lat) ~= n || numel(vel) ~= n || size(displacement,1) ~= n || ...
        size(displacement,2) ~= numel(timeDays)
    error('PHASE:SeriesExportShape', ...
        'Coordinates, velocities, epochs and displacements have inconsistent sizes.');
end
if isfield(series,'pointId') && numel(series.pointId) == n
    point = series.pointId(:);
else
    point = (1:n)';
end

paths = struct('xlsx',fullfile(exportFolder,[exportName '.xlsx']), ...
    'csv',fullfile(exportFolder,[exportName '.csv']));
% A shorter table written into an existing workbook would leave stale cells.
if isfile(paths.xlsx), builtin('delete',paths.xlsx); end

infos_points = table(point, lon, lat, vel);
writetable(infos_points, paths.xlsx, 'Range', 'A2:D500000');
table_p2 = [timeDays; displacement];
displacements = table(table_p2);
writetable(displacements, paths.xlsx, 'Range', 'E1');

displ_table_all = readtable(paths.xlsx);
writetable(displ_table_all, paths.csv, 'WriteMode', 'overwrite');
end
