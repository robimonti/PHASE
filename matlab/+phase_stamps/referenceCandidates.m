function [candidates, sensitivity] = referenceCandidates(series, radiusM, count, options)
%REFERENCECANDIDATES Suggest stable reference areas for a PSI export.
%   [CANDIDATES, SENSITIVITY] = phase_stamps.referenceCandidates(SERIES,
%   RADIUSM, COUNT) scans circles of radius RADIUSM (metres) centred on a
%   grid of spacing RADIUSM/2
%   over the PS of SERIES and returns up to COUNT (default 3)
%   non-overlapping circles whose PS velocities are least dispersed
%   (1.4826 * MAD), preferring denser circles when equal.
%
%   CANDIDATES is a struct array with centerLonLat, radiusM, pointCount,
%   velocityDispersion (mm/year) and meanVelocity (mm/year, in the current
%   reference). SENSITIVITY summarises how much the choice matters:
%   velocitySpread is the largest difference of meanVelocity among the
%   candidates, i.e. the change of every velocity when switching between
%   them (mm/year), and seriesSpread the largest difference of their mean
%   displacement series at any epoch (mm). Re-referencing shifts every
%   point by the same amount, so these are single numbers, not maps.
%
%   [...] = phase_stamps.referenceCandidates(..., OPTIONS) accepts
%   minPoints (default 10) and maxCentres (grid size limit, default 4000).
%
%   See also phase_stamps.rereference.

if nargin < 3 || isempty(count), count = 3; end
if nargin < 4 || isempty(options), options = struct(); end
minPoints = 10; if isfield(options,'minPoints'), minPoints = options.minPoints; end
maxCentres = 4000; if isfield(options,'maxCentres'), maxCentres = options.maxCentres; end
if ~(isscalar(radiusM) && radiusM > 0)
    error('PHASE:ReferenceArea','The candidate radius must be a positive number of metres.');
end

lon = series.lon(:); lat = series.lat(:); velocity = series.velocity(:);
valid = isfinite(lon) & isfinite(lat) & isfinite(velocity) & ...
    all(isfinite(series.displacement),2);
lon = lon(valid); lat = lat(valid); velocity = velocity(valid);
displacement = series.displacement(valid,:);
empty = struct('centerLonLat',{},'radiusM',{},'pointCount',{}, ...
    'velocityDispersion',{},'meanVelocity',{});
sensitivity = struct('velocitySpread',NaN,'seriesSpread',NaN);
candidates = empty;
if numel(lon) < minPoints, return; end

origin = [mean(lon) mean(lat)];
[x,y] = phase_stamps.localMetres(lon,lat,origin);
spacing = radiusM/2;
nx = floor((max(x)-min(x))/spacing) + 1;
ny = floor((max(y)-min(y))/spacing) + 1;
if nx*ny > maxCentres
    spacing = spacing * sqrt(nx*ny/maxCentres);
end
[gx,gy] = meshgrid(min(x):spacing:max(x)+spacing/2, min(y):spacing:max(y)+spacing/2);
centres = [gx(:) gy(:)];
neighbours = rangesearch([x y],centres,radiusM);

pointCount = cellfun(@numel,neighbours);
usable = find(pointCount >= minPoints);
dispersion = NaN(numel(usable),1);
for k = 1:numel(usable)
    v = velocity(neighbours{usable(k)});
    dispersion(k) = 1.4826 * median(abs(v - median(v)));
end
[~,order] = sortrows([dispersion -pointCount(usable)]);
chosen = zeros(0,1);
for k = order(:)'
    centre = centres(usable(k),:);
    if isempty(chosen) || all(hypot(centres(chosen,1)-centre(1), ...
            centres(chosen,2)-centre(2)) >= 2*radiusM)
        chosen(end+1,1) = usable(k); %#ok<AGROW>
        if numel(chosen) >= count, break; end
    end
end

earthRadius = 6371000;
meanSeries = zeros(numel(chosen),size(displacement,2));
for k = 1:numel(chosen)
    members = neighbours{chosen(k)};
    centre = centres(chosen(k),:);
    centreLon = origin(1) + rad2deg(centre(1)/(earthRadius*cosd(origin(2))));
    centreLat = origin(2) + rad2deg(centre(2)/earthRadius);
    v = velocity(members);
    candidates(k).centerLonLat = [centreLon centreLat];
    candidates(k).radiusM = radiusM;
    candidates(k).pointCount = numel(members);
    candidates(k).velocityDispersion = 1.4826 * median(abs(v - median(v)));
    candidates(k).meanVelocity = mean(v);
    meanSeries(k,:) = mean(displacement(members,:),1);
end
if numel(candidates) >= 2
    meanVelocities = [candidates.meanVelocity];
    sensitivity.velocitySpread = max(meanVelocities) - min(meanVelocities);
    sensitivity.seriesSpread = max(max(meanSeries,[],1) - min(meanSeries,[],1));
end
end
