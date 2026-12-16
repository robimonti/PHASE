function orbit = orbitDirection(headingDeg)
%ORBITDIRECTION 'ascending' or 'descending' from the satellite heading.
%   ORBIT = phase_project.orbitDirection(HEADINGDEG): a flight direction
%   with a northward component (heading within 90 degrees of north) is
%   ascending, otherwise descending. Sun-synchronous SAR orbits fly about
%   10-15 degrees from north or south, far from this boundary.
if cosd(double(headingDeg)) >= 0
    orbit = 'ascending';
else
    orbit = 'descending';
end
end
