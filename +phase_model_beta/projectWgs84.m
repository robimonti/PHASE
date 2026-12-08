function [x,y] = projectWgs84(crs,lonlat)
%PROJECTWGS84 Project WGS84 coordinates into the project CRS.
%   [X, Y] = phase_model_beta.projectWgs84(CRS, LONLAT) projects the N-by-2
%   [lon lat] matrix LONLAT with the projcrs CRS. Non-finite input or
%   output raises an error.
%
%   See also phase_model_beta.selectProjectUtm.
if size(lonlat,2)~=2 || any(~isfinite(lonlat(:)))
    error('PHASE_Model_beta:invalidCoordinates', ...
        'Project coordinates must be finite longitude/latitude pairs.');
end
[x,y] = projfwd(crs,lonlat(:,2),lonlat(:,1));
if any(~isfinite(x)) || any(~isfinite(y))
    error('PHASE_Model_beta:projectionFailed', ...
        'The selected CRS could not project all coordinates.');
end
end
