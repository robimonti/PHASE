function [centerLonLat,radiusM,area] = exportReference(exportPath)
%EXPORTREFERENCE Read the reference area of a PSI displacement export.
%   Use an explicitly re-referenced area when recorded in the series
%   metadata. Published project exports can also use a StaMPS configuration
%   from the matching dataset. Older exports may have no known reference.
centerLonLat = [NaN NaN];
radiusM = NaN;
area = struct('type','unknown');
[folder,name] = fileparts(exportPath);
metadata = phase_stamps.seriesMetadata(folder,name);
if isfield(metadata,'reference') && isfield(metadata.reference,'area')
    area = metadata.reference.area;
    if strcmpi(area.type,'circle')
        centerLonLat = double(area.centerLonLat(:))';
        radiusM = double(area.radiusM);
    end
    return
end
if isfield(metadata,'referenceArea')
    area = metadata.referenceArea;
    if strcmpi(area.type,'circle')
        centerLonLat = double(area.centerLonLat(:))';
        radiusM = double(area.radiusM);
    end
    return
end

[dataset,leaf] = fileparts(folder);
if ~strcmpi(leaf,'EXPORT')
    root = phase_project.findRoot(folder);
    if ~isempty(root)
        p = phase_project.paths(root);
        dataset = fullfile(p.stamps,leaf);
    end
end
configPath = fullfile(dataset,'input_StaMPS.mat');
if ~isfile(configPath), return; end
try
    saved = load(configPath,'ref_centre_lonlat','ref_radius');
catch
    return
end
if ~isfield(saved,'ref_centre_lonlat') || ~isfield(saved,'ref_radius'), return; end
centre = double(saved.ref_centre_lonlat(:))';
if isequal(centre,[0 0])
    area = struct('type','whole');
elseif numel(centre)==2 && all(isfinite(centre)) && isfinite(saved.ref_radius)
    centerLonLat = centre;
    radiusM = double(saved.ref_radius);
    area = struct('type','circle','centerLonLat',centerLonLat,'radiusM',radiusM);
end
end
