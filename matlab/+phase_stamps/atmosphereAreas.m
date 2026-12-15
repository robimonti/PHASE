function areas = atmosphereAreas(cfg,lonlat,height)
%ATMOSPHEREAREAS PS used to estimate and to evaluate the atmospheric correction.
%   AREAS = phase_stamps.atmosphereAreas(CFG, LONLAT, HEIGHT) returns a
%   struct with
%     estimation         - logical, PS inside CFG.atmosphere_estimation_polygon
%                          (all PS when the polygon is empty);
%     validation         - logical, PS inside CFG.atmosphere_validation_polygon
%                          (none when the polygon is empty);
%     heightRangeM       - [min max] height of the estimation PS (linear only);
%     outsideHeightCount - PS outside that range, where the linear
%                          correction is extrapolated (linear only);
%     warnings           - cell array of messages for the log and the page.
%   LONLAT is N x 2, HEIGHT has N elements. Both polygons are [lon lat]
%   vertex lists, independent of the displacement reference area.
%
%   For the TRAIN linear method (a_linear) the two areas must not share PS
%   and the estimation area needs at least 10 finite PS spanning 10 m of
%   height; otherwise an error is raised before the run continues.
%
%   See also phase_stamps.prepareAtmosphere, phase_stamps.assessAtmosphere.

n = size(lonlat,1);
areas = struct('estimation',true(n,1),'validation',false(n,1), ...
    'warnings',{{}},'heightRangeM',[NaN NaN],'outsideHeightCount',0);
if ~isempty(cfg.atmosphere_estimation_polygon)
    p = cfg.atmosphere_estimation_polygon;
    areas.estimation = inpolygon(lonlat(:,1),lonlat(:,2),p(:,1),p(:,2));
end
if ~isempty(cfg.atmosphere_validation_polygon)
    p = cfg.atmosphere_validation_polygon;
    areas.validation = inpolygon(lonlat(:,1),lonlat(:,2),p(:,1),p(:,2));
end

% Checks of the linear phase/height fit. ERA5 and GACOS do not fit the
% SAR phase, so for them the estimation area has no role.
if strcmp(cfg.tropo_method,'a_linear')
    if any(areas.estimation & areas.validation)
        error('PHASE:AtmosphereOverlap', ...
            'Linear estimation and independent evaluation areas contain shared PS. Draw disjoint areas.');
    end
    h = double(height(areas.estimation));
    if numel(h) < 10 || any(~isfinite(h)) || range(h) < 10
        error('PHASE:AtmosphereEstimation', ...
            ['Linear estimation needs at least 10 finite PS spanning at least 10 m of elevation. ' ...
            'Choose a stable area with enough height diversity.']);
    end
    areas.heightRangeM = [min(h) max(h)];
    areas.outsideHeightCount = nnz(height < min(h) | height > max(h));
    if isempty(cfg.atmosphere_estimation_polygon)
        areas.warnings{end+1} = ['Linear correction was estimated over the entire AOI; ' ...
            'deformation correlated with height may be removed.'];
    end
    if areas.outsideHeightCount > 0
        areas.warnings{end+1} = sprintf(['%d PS are outside the estimation height range: ' ...
            'the linear correction is extrapolated there.'],areas.outsideHeightCount);
    end
end
if nnz(areas.validation) < 10
    areas.warnings{end+1} = 'Fewer than 10 independent evaluation PS: insufficient evidence to assess improvement.';
end
end
