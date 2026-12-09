function series = readSeriesExport(pathValue)
%READSERIESEXPORT Read a PSI displacement export (CSV or XLSX).
%   SERIES = phase_stamps.readSeriesExport(PATH) reads a file written by
%   phase_stamps.writeSeriesExport, with the same parsing as PHASE Model.
%   SERIES has the fields path, pointId, lon, lat, velocity (column
%   vectors), timeDays (row vector, days) and displacement (points x
%   epochs, mm).
%
%   See also phase_stamps.writeSeriesExport.

if ~isfile(pathValue)
    error('PHASE:SeriesExportMissing','Displacement export not found: %s',pathValue);
end
[~,~,extension] = fileparts(pathValue);
switch lower(extension)
    case '.xlsx'
        values = readmatrix(pathValue);
    case '.csv'
        values = readmatrix(pathValue,'DecimalSeparator',',');
    otherwise
        error('PHASE:SeriesExportType','The export must be a .csv or .xlsx file: %s',pathValue);
end
if size(values,1) < 3 || size(values,2) < 5
    error('PHASE:SeriesExportLayout', ...
        'The export has no displacement time series: %s',pathValue);
end
data = values(3:end,:);
data = data(any(isfinite(data),2),:);
series = struct();
series.path = pathValue;
series.pointId = data(:,1);
series.lon = data(:,2);
series.lat = data(:,3);
series.velocity = data(:,4);
series.timeDays = values(2,5:end);
series.displacement = data(:,5:end);
if any(~isfinite(series.timeDays))
    error('PHASE:SeriesExportLayout','The export has invalid epochs: %s',pathValue);
end
end
