function series = readSeriesExport(pathValue)
%READSERIESEXPORT Read a PSI displacement export (CSV or XLSX).
%   SERIES = phase_stamps.readSeriesExport(PATH) reads a file written by
%   phase_stamps.writeSeriesExport. The row whose first cell is "point"
%   holds the column names point, lon, lat, vel and, from column 5, the
%   epochs in days; the rows below hold one PS each. The cells are parsed
%   directly (no header detection), so the result does not depend on the
%   import heuristics of readmatrix.
%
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
        cells = readcell(pathValue);
    case '.csv'
        cells = csvCells(pathValue);
    otherwise
        error('PHASE:SeriesExportType','The export must be a .csv or .xlsx file: %s',pathValue);
end
header = find(cellfun(@(c) (ischar(c) || isstring(c)) && strcmpi(strtrim(char(c)),'point'), cells(:,1)),1);
if isempty(header) || size(cells,2) < 5
    error('PHASE:SeriesExportLayout', ...
        'No "point" header row in %s. First lines:\n%s',pathValue,preview(cells));
end
timeDays = toNumbers(cells(header,5:end));
last = find(isfinite(timeDays),1,'last');
values = toNumbers(cells(header+1:end,1:4+last));
values = values(any(isfinite(values),2),:);
series = struct();
series.path = pathValue;
series.pointId = values(:,1);
series.lon = values(:,2);
series.lat = values(:,3);
series.velocity = values(:,4);
series.timeDays = timeDays(1:last);
series.displacement = values(:,5:end);
if isempty(last) || any(~isfinite(series.timeDays))
    error('PHASE:SeriesExportLayout','The export has invalid epochs: %s. First lines:\n%s', ...
        pathValue,preview(cells));
end
end

function cells = csvCells(pathValue)
% Cells of a comma-separated file, as text.
lines = splitlines(string(fileread(pathValue)));
lines = lines(strlength(strtrim(lines)) > 0);
parts = arrayfun(@(line) split(line,",")',lines,'UniformOutput',false);
width = max(cellfun(@numel,parts));
cells = repmat({''},numel(parts),width);
for k = 1:numel(parts)
    cells(k,1:numel(parts{k})) = cellstr(strip(parts{k},'"'));
end
end

function values = toNumbers(cells)
% Numeric value of each cell (text is parsed, anything else is NaN).
values = NaN(size(cells));
for k = 1:numel(cells)
    c = cells{k};
    if isnumeric(c) && isscalar(c)
        values(k) = double(c);
    elseif ischar(c) || isstring(c)
        values(k) = str2double(c);
    end
end
end

function text = preview(cells)
% First rows and columns of CELLS, for error messages.
rows = min(3,size(cells,1)); columns = min(7,size(cells,2));
text = '';
for r = 1:rows
    items = cellfun(@(c) char(string(c)),cells(r,1:columns),'UniformOutput',false);
    text = [text strjoin(items,' | ') newline]; %#ok<AGROW>
end
end
