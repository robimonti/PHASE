function points = readTsPointList(pathValue, defaultRadius)
%READTSPOINTLIST Point list of the TS Points page from a CSV file.
%   POINTS = phase_stamps.readTsPointList(PATHVALUE, DEFAULTRADIUS) reads
%   the columns id, lon, lat and, if present, radius_m (DEFAULTRADIUS
%   otherwise) and returns a table with variables id, lon, lat, radius_m.
%   Errors when a column is missing or a coordinate or radius is invalid.
%
%   See also phase_stamps.writeTsPointList.

tableValue = readtable(pathValue,'TextType','string');
required = {'id','lon','lat'};
if ~all(ismember(required,tableValue.Properties.VariableNames))
    error('PHASE_StaMPS:pickerCsv', ...
        'The CSV must contain id, lon and lat columns.');
end
if ~ismember('radius_m',tableValue.Properties.VariableNames)
    tableValue.radius_m = repmat(defaultRadius,height(tableValue),1);
end
if any(~isfinite(tableValue.lon) | abs(tableValue.lon)>180 | ...
       ~isfinite(tableValue.lat) | abs(tableValue.lat)>90 | ...
       ~isfinite(tableValue.radius_m) | tableValue.radius_m<=0)
    error('PHASE_StaMPS:pickerCsv', ...
        'The point list contains invalid coordinates or radii.');
end
points = table(string(tableValue.id),double(tableValue.lon), ...
    double(tableValue.lat),double(tableValue.radius_m), ...
    'VariableNames',{'id','lon','lat','radius_m'});
end
