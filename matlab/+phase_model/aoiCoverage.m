function message = aoiCoverage(cfg,root)
%AOICOVERAGE Warn if imported vertices extend beyond the stack or PS hull.
%   The convex hull tests outer support. It cannot establish sampling
%   density or detect gaps inside the surveyed area.
message = '';
if cfg.flag_AOIbb
    vertices = cfg.aoi_polygon_lonlat;
    if isempty(vertices)
        vertices = [cfg.lonMinAOI cfg.latMinAOI; cfg.lonMaxAOI cfg.latMinAOI; ...
            cfg.lonMaxAOI cfg.latMaxAOI; cfg.lonMinAOI cfg.latMaxAOI];
    end
else
    vertices = phase_model.readAoiShapefile(cfg.filepathAOI,cfg.filepathIN);
end
vertices = vertices(all(isfinite(vertices),2),:);
[pre,info] = phase_preprocessing.loadConfig(root);
if info.exists && any(vertices(:,1)<pre.lon_min | vertices(:,1)>pre.lon_max | ...
        vertices(:,2)<pre.lat_min | vertices(:,2)>pre.lat_max)
    message = 'The imported AOI extends outside the preprocessing AOI of this track.';
    return
end
if ~isfile(cfg.filepathIN)
    message = 'Select a displacement export to check PS coverage of the imported AOI.';
    return
end
try
    series = phase_project.readSeriesExport(cfg.filepathIN);
    xy = unique([series.lon,series.lat],'rows');
    xy = xy(all(isfinite(xy),2),:);
    hull = convhull(xy);
    if ~all(inpolygon(vertices(:,1),vertices(:,2),xy(hull,1),xy(hull,2)))
        message = 'The imported AOI extends outside the PS footprint. Some model nodes may lack nearby observations.';
    end
catch ME
    message = sprintf('PS coverage of the imported AOI could not be checked. %s',ME.message);
end
end
