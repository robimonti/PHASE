function summary = writeSeriesGeometry(exportFolder, exportName, pointId, lon, lat, incidenceDeg, headingDeg, lookSide)
%WRITESERIESGEOMETRY Write the line-of-sight geometry of a PSI export.
%   SUMMARY = phase_stamps.writeSeriesGeometry(EXPORTFOLDER, EXPORTNAME,
%   POINTID, LON, LAT, INCIDENCEDEG, HEADINGDEG) writes
%   EXPORTFOLDER/EXPORTNAME_geometry.csv with one row per point:
%     point, lon, lat, incidence_deg, heading_deg, los_east, los_north, los_up
%   where los_* is the unit vector from the ground to the satellite
%   (phase_project.losVector). LOOKSIDE is 'right' (default, every
%   Sentinel-1 acquisition) or 'left'. The displacement export itself is
%   not changed.
%
%   SUMMARY (for the export's _series.json) has the fields file, lookSide,
%   orbit ('ascending' or 'descending', from the heading), headingDeg,
%   incidenceMeanDeg, incidenceMinDeg, incidenceMaxDeg, pointsWithGeometry
%   and losConvention.
%
%   See also phase_stamps.psGeometry, phase_project.readSeriesGeometry.
if nargin < 8 || isempty(lookSide), lookSide = 'right'; end
lookSide = lower(char(string(lookSide)));
if ~any(strcmp(lookSide,{'right','left'}))
    error('PHASE:SeriesGeometryLookSide','Look side must be ''right'' or ''left''.');
end
pointId = double(pointId(:)); lon = double(lon(:)); lat = double(lat(:));
incidenceDeg = double(incidenceDeg(:));
n = numel(pointId);
if numel(lon) ~= n || numel(lat) ~= n || numel(incidenceDeg) ~= n
    error('PHASE:SeriesGeometryShape','Points, coordinates and incidence have different sizes.');
end
headingDeg = mod(double(headingDeg),360);
los = phase_project.losVector(incidenceDeg,headingDeg,lookSide);
fileName = [exportName '_geometry.csv'];
rows = table(pointId,lon,lat,incidenceDeg,repmat(headingDeg,n,1),los(:,1),los(:,2),los(:,3), ...
    'VariableNames',{'point','lon','lat','incidence_deg','heading_deg','los_east','los_north','los_up'});
if ~isfolder(exportFolder), mkdir(exportFolder); end
writetable(rows,fullfile(exportFolder,fileName));

known = incidenceDeg(isfinite(incidenceDeg));
summary = struct('file',fileName,'lookSide',lookSide, ...
    'orbit',phase_project.orbitDirection(headingDeg), ...
    'headingDeg',headingDeg, ...
    'incidenceMeanDeg',meanOrNaN(known), ...
    'incidenceMinDeg',minOrNaN(known),'incidenceMaxDeg',maxOrNaN(known), ...
    'pointsWithGeometry',numel(known), ...
    'losConvention','positive towards the satellite');
end

function value = meanOrNaN(x)
%MEANORNAN Mean, NaN for an empty input.
if isempty(x), value = NaN; else, value = mean(x); end
end
function value = minOrNaN(x)
%MINORNAN Minimum, NaN for an empty input.
if isempty(x), value = NaN; else, value = min(x); end
end
function value = maxOrNaN(x)
%MAXORNAN Maximum, NaN for an empty input.
if isempty(x), value = NaN; else, value = max(x); end
end
