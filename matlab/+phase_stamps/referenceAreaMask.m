function inside = referenceAreaMask(lon, lat, area)
%REFERENCEAREAMASK Points inside a reference area (circle or polygon).
%   INSIDE = phase_stamps.referenceAreaMask(LON, LAT, AREA) returns a
%   logical column vector. AREA.type is 'circle' (centerLonLat = [lon lat],
%   radiusM, distances on the local tangent plane) or 'polygon' (lonlat,
%   N x 2).
%
%   See also phase_stamps.rereference.

lon = lon(:);
lat = lat(:);
type = 'circle';
if isfield(area,'type') && ~isempty(area.type), type = lower(char(string(area.type))); end
switch type
    case 'circle'
        centre = double(area.centerLonLat(:))';
        radius = double(area.radiusM);
        if numel(centre) ~= 2 || any(~isfinite(centre)) || ~isscalar(radius) || ~(radius > 0)
            error('PHASE:ReferenceArea', ...
                'A circular reference area needs a valid centre (lon, lat) and a positive radius in metres.');
        end
        [x,y] = phase_stamps.localMetres(lon,lat,centre);
        inside = hypot(x,y) <= radius;
    case 'polygon'
        vertices = double(area.lonlat);
        if size(vertices,2) ~= 2 || size(vertices,1) < 3
            error('PHASE:ReferenceArea','A polygonal reference area needs at least three [lon lat] vertices.');
        end
        inside = inpolygon(lon,lat,vertices(:,1),vertices(:,2));
    otherwise
        error('PHASE:ReferenceArea','Unknown reference area type: %s.',type);
end
end
