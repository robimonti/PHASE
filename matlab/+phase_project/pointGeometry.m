function incidenceDeg = pointGeometry(lonPS, latPS, incidencePS, lon, lat)
%POINTGEOMETRY Incidence angle at output points from the incidence of PS.
%   INCIDENCEDEG = phase_project.pointGeometry(LONPS, LATPS, INCIDENCEPS,
%   LON, LAT) returns the incidence angle (degrees) at LON/LAT. Points that
%   coincide with a PS (within 1e-6 degrees) take its value; the others take
%   a plane fitted to the PS incidences in longitude and latitude.
%
%   The incidence angle varies smoothly with slant range (a fraction of a
%   degree over the few kilometres of a PHASE area of interest), so a plane
%   reproduces it to well below 0.01 degrees. With fewer than three PS, or
%   PS on a line, the mean is used.
%
%   See also phase_project.readSeriesGeometry, phase_project.losVector.
lonPS = double(lonPS(:)); latPS = double(latPS(:)); incidencePS = double(incidencePS(:));
lon = double(lon(:)); lat = double(lat(:));
known = isfinite(lonPS) & isfinite(latPS) & isfinite(incidencePS);
lonPS = lonPS(known); latPS = latPS(known); incidencePS = incidencePS(known);
incidenceDeg = NaN(numel(lon),1);
if isempty(incidencePS), return; end

lon0 = mean(lonPS); lat0 = mean(latPS);
design = [ones(numel(lonPS),1) lonPS-lon0 latPS-lat0];
if numel(incidencePS) >= 3 && rank(design) == 3
    coefficients = design\incidencePS;
    incidenceDeg = [ones(numel(lon),1) lon-lon0 lat-lat0]*coefficients;
else
    incidenceDeg(:) = mean(incidencePS);
end
[matched,index] = ismembertol([lon lat],[lonPS latPS],1e-6,'ByRows',true,'DataScale',1);
incidenceDeg(matched) = incidencePS(index(matched));
end
