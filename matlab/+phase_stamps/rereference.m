function [referenced, info] = rereference(series, area, options)
%REREFERENCE Refer PSI displacements and velocities to a new reference area.
%   [REFERENCED, INFO] = phase_stamps.rereference(SERIES, AREA) subtracts
%   from every point the mean displacement series and the mean velocity of
%   the points inside AREA, the same operation StaMPS performs for its
%   reference area (ref_centre_lonlat, ref_radius):
%       r(t) = mean over AREA of d(t),   d'(t) = d(t) - r(t),
%       v'   = v - mean over AREA of v.
%   The operation is linear, so it can be applied to an existing export
%   without running StaMPS again.
%
%   SERIES is a struct from phase_project.readSeriesExport. AREA is a
%   struct with type 'circle' (centerLonLat = [lon lat], radiusM) or
%   'polygon' (lonlat, N x 2).
%
%   [...] = phase_stamps.rereference(SERIES, AREA, OPTIONS) accepts:
%       excludeOutliers   - drop reference points whose velocity differs
%                           from the median by more than outlierSigma
%                           robust standard deviations (default false)
%       outlierSigma      - threshold for excludeOutliers (default 3)
%       minPoints         - minimum number of reference points (default 5)
%       maxDispersion     - velocity dispersion above which a warning is
%                           issued, mm/year (default 1)
%
%   INFO describes the reference: pointCount, candidateCount,
%   excludedCount, indices, velocityShift (mm/year, subtracted from every
%   velocity), velocityDispersion (1.4826 * MAD of the reference
%   velocities, mm/year), referenceSeries r(t) and referenceSpread (std of
%   the reference points at each epoch, mm), referenceStdOfMean
%   (referenceSpread / sqrt(pointCount): a lower bound, since neighbouring
%   points are correlated), seriesVelocity and annualAmplitude of r(t)
%   (least squares, mm/year and mm) and warnings (cell array of text).
%
%   See also phase_stamps.referenceCandidates,
%   phase_stamps.createReferencedExport.

if nargin < 3 || isempty(options), options = struct(); end
excludeOutliers = optionValue(options,'excludeOutliers',false);
outlierSigma = optionValue(options,'outlierSigma',3);
minPoints = optionValue(options,'minPoints',5);
maxDispersion = optionValue(options,'maxDispersion',1);

lon = series.lon(:);
lat = series.lat(:);
velocity = series.velocity(:);
displacement = series.displacement;
valid = isfinite(lon) & isfinite(lat) & isfinite(velocity) & ...
    all(isfinite(displacement),2);
inside = valid & phase_stamps.referenceAreaMask(lon,lat,area);
indices = find(inside);
candidateCount = numel(indices);

excludedCount = 0;
if excludeOutliers && candidateCount > 2
    v = velocity(indices);
    spread = 1.4826 * median(abs(v - median(v)));
    keep = abs(v - median(v)) <= outlierSigma * max(spread, eps);
    excludedCount = nnz(~keep);
    indices = indices(keep);
end
pointCount = numel(indices);
if pointCount < minPoints
    error('PHASE:ReferenceTooFewPoints', ...
        'The reference area contains %d valid PS (at least %d are needed). Enlarge it or move it to a denser area.', ...
        pointCount, minPoints);
end

referenceSeries = mean(displacement(indices,:),1);
velocityShift = mean(velocity(indices));
referenced = series;
referenced.displacement = displacement - referenceSeries;
referenced.velocity = velocity - velocityShift;

referenceVelocities = velocity(indices);
info = struct();
info.pointCount = pointCount;
info.candidateCount = candidateCount;
info.excludedCount = excludedCount;
info.indices = indices;
info.velocityShift = velocityShift;
info.velocityDispersion = 1.4826 * median(abs(referenceVelocities - median(referenceVelocities)));
info.referenceSeries = referenceSeries;
if pointCount > 1
    info.referenceSpread = std(displacement(indices,:),0,1);
else
    info.referenceSpread = zeros(size(referenceSeries));
end
info.referenceStdOfMean = info.referenceSpread / sqrt(pointCount);
[info.seriesVelocity, info.annualAmplitude] = describeSeries( ...
    series.timeDays(:), referenceSeries(:));

warnings = {};
if pointCount < 10
    warnings{end+1} = sprintf('Only %d PS in the reference area: the reference is sensitive to individual points.', pointCount);
end
if info.velocityDispersion > maxDispersion
    warnings{end+1} = sprintf(['The velocities of the reference PS are dispersed (%.2f mm/year > %.2f): ' ...
        'the area may not be stable.'], info.velocityDispersion, maxDispersion);
end
if excludedCount > 0
    warnings{end+1} = sprintf('%d reference PS with anomalous velocity were excluded.', excludedCount);
end
info.warnings = warnings;
end

function [velocity, annualAmplitude] = describeSeries(t, r)
% Linear rate (mm/year) and, for series spanning a year, annual amplitude.
velocity = NaN;
annualAmplitude = NaN;
span = max(t) - min(t);
if numel(t) < 3 || span <= 0, return; end
tc = (t - mean(t)) / 365.25;
if span >= 365.25 && numel(t) >= 5
    design = [ones(size(tc)) tc sin(2*pi*tc) cos(2*pi*tc)];
    coefficients = design \ r;
    annualAmplitude = hypot(coefficients(3), coefficients(4));
else
    coefficients = [ones(size(tc)) tc] \ r;
end
velocity = coefficients(2);
end

function value = optionValue(options, name, default)
if isfield(options,name) && ~isempty(options.(name))
    value = options.(name);
else
    value = default;
end
end
