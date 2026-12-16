function v = losVector(incidenceDeg, headingDeg, lookSide)
%LOSVECTOR Unit vector from the ground to the satellite (east, north, up).
%   V = phase_project.losVector(INCIDENCEDEG, HEADINGDEG) returns an N-by-3
%   matrix [east north up] for a right-looking sensor with incidence angle
%   INCIDENCEDEG (from the ellipsoid vertical) and heading HEADINGDEG
%   (flight direction, degrees clockwise from north). Scalars expand to the
%   size of the other input.
%
%   V = phase_project.losVector(..., LOOKSIDE) accepts 'right' (default)
%   or 'left'.
%
%   A line-of-sight displacement d_LOS, positive towards the satellite (the
%   PHASE and StaMPS convention), relates to the ground displacement by
%   d_LOS = V * [d_east; d_north; d_up].
if nargin < 3 || isempty(lookSide), lookSide = 'right'; end
switch lower(char(string(lookSide)))
    case 'right', side = 1;
    case 'left',  side = -1;
    otherwise
        error('PHASE:LookSide','Look side must be ''right'' or ''left''.');
end
incidence = deg2rad(double(incidenceDeg(:)));
heading = deg2rad(double(headingDeg(:)));
if isscalar(incidence), incidence = repmat(incidence,size(heading)); end
if isscalar(heading), heading = repmat(heading,size(incidence)); end
if numel(incidence) ~= numel(heading)
    error('PHASE:LosVectorSize','Incidence and heading have different sizes.');
end
% The sensor looks 90 degrees to the right (left) of the flight direction;
% the vector to the satellite points the opposite way, raised by the
% incidence angle.
v = [-side*sin(incidence).*cos(heading), ...
      side*sin(incidence).*sin(heading), ...
      cos(incidence)];
end
