function series = readSeriesExport(pathValue)
%READSERIESEXPORT Read a PSI displacement time-series file (XLSX or CSV).
%   SERIES = phase_project.readSeriesExport(PATH) reads the export of PHASE
%   StaMPS (phase_stamps.writeSeriesExport) or a file in the same layout:
%   one row with the epochs in days from column 5, then one PS per row with
%   point number, lon, lat, velocity (mm/year) and displacements (mm).
%
%   The export written by PHASE StaMPS has two header rows: since 7.6.0
%   row 1 holds the column names (point, lon, lat, velocity_mm_per_year and
%   the dates) and row 2 "days" and the epochs; earlier exports have
%   Var1..Var4 or the epoch names in row 1. The PS rows are the rows whose
%   first four cells are numbers; the epoch row is the one just above the
%   first of them. A wrapped phase export (_phW, see
%   phase_stamps.exportWrappedPhase) has the same layout without velocity
%   and is refused. Every cell is read as a
%   number with no automatic header detection: readmatrix with its default
%   options drops the header rows of the CSV, and its comma decimal
%   separator (used by PHASE Model before 7.4.0) breaks comma-delimited
%   files. CSV files may use "," (decimal point) or ";" (decimal comma, as
%   saved by Excel with a European locale) as delimiter.
%
%   SERIES has the fields path, pointId, lon, lat, velocity (column
%   vectors), timeDays (row vector, days from the time origin of the
%   export) and displacement (points x epochs, mm).
%
%   See also phase_stamps.writeSeriesExport.

if ~isfile(pathValue)
    error('PHASE:SeriesExportMissing','Displacement time-series file not found: %s',pathValue);
end
[folder,name,extension] = fileparts(pathValue);
if endsWith(name,'_phW') || isWrappedSidecar(fullfile(folder,[name '.json']))
    error('PHASE:SeriesExportWrapped', ...
        ['%s is a wrapped phase export (radians, no velocity): it cannot be modelled as ' ...
        'displacement. Choose the displacement time series of the dataset.'],pathValue);
end
switch lower(extension)
    case '.xlsx'
        options = detectImportOptions(pathValue);
        options.DataRange = 'A1';
    case '.csv'
        [delimiter,decimal] = csvFormat(pathValue);
        options = detectImportOptions(pathValue,'FileType','text', ...
            'Delimiter',delimiter,'DecimalSeparator',decimal);
        options.DataLines = [1 Inf];
    otherwise
        error('PHASE:SeriesExportType', ...
            'The displacement time series must be an XLSX or CSV file: %s',pathValue);
end
% Text cells (column names, the point/lon/lat/vel header) become NaN.
options = setvartype(options,'double');
values = readmatrix(pathValue,options);

firstPoint = [];
if size(values,2) >= 5
    firstPoint = find(all(isfinite(values(:,1:4)),2),1);
end
if isempty(firstPoint) || firstPoint < 2
    error('PHASE:SeriesExportLayout', ...
        ['%s is not a PHASE displacement time series: expected an epoch row and then ' ...
        'one row per PS (point, lon, lat, velocity, displacements).'],pathValue);
end
timeDays = values(firstPoint-1,5:end);
last = find(isfinite(timeDays),1,'last');
if isempty(last) || any(~isfinite(timeDays(1:last)))
    error('PHASE:SeriesExportLayout','The epochs of %s (row %d from column 5) are not numbers.', ...
        pathValue,firstPoint-1);
end
rows = values(firstPoint:end,1:4+last);
rows = rows(any(isfinite(rows),2),:);   % blank lines at the end of the file

series = struct();
series.path = pathValue;
series.pointId = rows(:,1);
series.lon = rows(:,2);
series.lat = rows(:,3);
series.velocity = rows(:,4);
series.timeDays = timeDays(1:last);
series.displacement = rows(:,5:end);
end

function [delimiter,decimal] = csvFormat(pathValue)
% Delimiter and decimal separator, from the first line of the file.
handle = fopen(pathValue,'r');
if handle < 0
    error('PHASE:SeriesExportMissing','Cannot open %s.',pathValue);
end
closer = onCleanup(@()fclose(handle));
firstLine = fgetl(handle);
if ~ischar(firstLine), firstLine = ''; end
if count(firstLine,';') > count(firstLine,',')
    delimiter = ';'; decimal = ',';
else
    delimiter = ','; decimal = '.';
end
end

function wrapped = isWrappedSidecar(pathValue)
% True when the JSON metadata next to the file describes a wrapped phase.
wrapped = false;
if ~isfile(pathValue), return; end
try
    metadata = jsondecode(fileread(pathValue));
    wrapped = isfield(metadata,'quantity') && contains(lower(char(string(metadata.quantity))),'wrapped');
catch
    % Unreadable metadata says nothing about the file.
end
end
