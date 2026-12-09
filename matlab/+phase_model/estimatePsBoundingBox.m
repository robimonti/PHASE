function bounds = estimatePsBoundingBox(filepath)
%ESTIMATEPSBOUNDINGBOX Geographic extent of the PS in a time-series file.
%   BOUNDS = phase_model.estimatePsBoundingBox(FILEPATH) reads the
%   PHASE XLSX or CSV time series FILEPATH with
%   phase_project.readSeriesExport and returns
%   BOUNDS = [lonMin lonMax latMin latMax], padded by 0.5% of each range.
%   Invalid coordinates are ignored.

filepath = char(string(filepath));
if isempty(strtrim(filepath)) || ~isfile(filepath)
    error('PHASE_Model:inputMissing', ...
        'Select an existing displacement time-series XLSX/CSV file first.');
end
[~,~,extension] = fileparts(filepath);
if ~any(strcmpi(extension,{'.xlsx','.csv'}))
    error('PHASE_Model:invalidInputType', ...
        'The displacement time series must be an XLSX or CSV file.');
end

series = phase_project.readSeriesExport(filepath);
coordinates = [series.lon, series.lat];
valid = all(isfinite(coordinates),2) & ...
    coordinates(:,1) >= -180 & coordinates(:,1) <= 180 & ...
    coordinates(:,2) >= -90 & coordinates(:,2) <= 90;
coordinates = coordinates(valid,:);
if isempty(coordinates)
    error('PHASE_Model:noCoordinates', ...
        'No valid PS longitude/latitude coordinates were found.');
end

lonLimits = [min(coordinates(:,1)) max(coordinates(:,1))];
latLimits = [min(coordinates(:,2)) max(coordinates(:,2))];
lonPadding = max(diff(lonLimits) * 0.005,1e-6);
latPadding = max(diff(latLimits) * 0.005,1e-6);
bounds = [ ...
    max(-180,lonLimits(1)-lonPadding), ...
    min(180,lonLimits(2)+lonPadding), ...
    max(-90,latLimits(1)-latPadding), ...
    min(90,latLimits(2)+latPadding)];
end
