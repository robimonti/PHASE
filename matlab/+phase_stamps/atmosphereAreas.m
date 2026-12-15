function areas=atmosphereAreas(cfg,lonlat,height)
%ATMOSPHEREAREAS Independent estimation/evaluation masks, distinct from reference.
areas=struct('estimation',true(size(lonlat,1),1),'validation',false(size(lonlat,1),1), ...
    'warnings',{{}},'heightRangeM',[NaN NaN],'outsideHeightCount',0);
if ~isempty(cfg.atmosphere_estimation_polygon)
    p=cfg.atmosphere_estimation_polygon;
    areas.estimation=inpolygon(lonlat(:,1),lonlat(:,2),p(:,1),p(:,2));
end
if ~isempty(cfg.atmosphere_validation_polygon)
    p=cfg.atmosphere_validation_polygon;
    areas.validation=inpolygon(lonlat(:,1),lonlat(:,2),p(:,1),p(:,2));
end
if strcmp(cfg.tropo_method,'a_linear')
    if any(areas.estimation & areas.validation)
        error('PHASE:AtmosphereOverlap','Linear estimation and independent evaluation areas contain shared PS. Draw disjoint areas.');
    end
    h=double(height(areas.estimation));
    if numel(h)<10 || any(~isfinite(h)) || range(h)<10
        error('PHASE:AtmosphereEstimation','Linear estimation needs at least 10 finite PS spanning at least 10 m of elevation. Choose a stable area with enough height diversity.');
    end
    areas.heightRangeM=[min(h) max(h)];
    areas.outsideHeightCount=nnz(height<min(h)|height>max(h));
    if isempty(cfg.atmosphere_estimation_polygon)
        areas.warnings{end+1}='Linear correction was estimated over the entire AOI; deformation correlated with height may be removed.';
    end
    if areas.outsideHeightCount>0
        areas.warnings{end+1}=sprintf('%d PS are outside the estimation height range: the linear correction is extrapolated there.',areas.outsideHeightCount);
    end
end
if nnz(areas.validation)<10
    areas.warnings{end+1}='Fewer than 10 independent evaluation PS: insufficient evidence to assess improvement.';
end
end
