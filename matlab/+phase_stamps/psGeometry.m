function geometry = psGeometry(workDir, lon, lat)
%PSGEOMETRY Incidence and heading of PS taken from a StaMPS processing folder.
%   GEOMETRY = phase_stamps.psGeometry(WORKDIR, LON, LAT) reads the PS of
%   the current StaMPS version in WORKDIR (psver.mat, ps<N>.mat and
%   la<N>.mat) and the heading (parms.mat) and returns, for each LON/LAT,
%   the incidence angle of the PS at those coordinates. GEOMETRY has the
%   fields incidenceDeg (NaN where no PS matches), headingDeg (scalar) and
%   matched (logical).
%
%   For SNAP and GAMMA processing StaMPS (ps_load_initial_gamma) stores in
%   la<N>.mat the incidence angle from the ellipsoid vertical of each PS,
%   in radians, not the look angle at the sensor; it is used unchanged.
%
%   Points are matched by coordinates (within 1e-6 degrees, about 0.1 m),
%   so the function also serves exports written by earlier PHASE versions.
%
%   Errors PHASE:PsGeometryMissing when the StaMPS files are not there.
%
%   See also phase_stamps.writeSeriesGeometry, phase_project.readSeriesGeometry.
lon = double(lon(:)); lat = double(lat(:));
psverFile = fullfile(workDir,'psver.mat');
if ~isfile(psverFile)
    error('PHASE:PsGeometryMissing','No StaMPS processing in %s.',workDir);
end
version = load(psverFile,'psver');
psFile = fullfile(workDir,sprintf('ps%d.mat',version.psver));
laFile = fullfile(workDir,sprintf('la%d.mat',version.psver));
parmsFile = fullfile(workDir,'parms.mat');
if ~isfile(psFile) || ~isfile(laFile) || ~isfile(parmsFile)
    error('PHASE:PsGeometryMissing', ...
        'The StaMPS geometry files (ps%d.mat, la%d.mat, parms.mat) are missing in %s.', ...
        version.psver,version.psver,workDir);
end
ps = load(psFile,'lonlat');
la = load(laFile,'la');
parms = load(parmsFile,'heading');
if ~isfield(parms,'heading') || isempty(parms.heading)
    error('PHASE:PsGeometryMissing','parms.mat in %s has no heading.',workDir);
end
psLonLat = double(ps.lonlat);
incidence = rad2deg(double(la.la(:)));
if size(psLonLat,1) ~= numel(incidence)
    error('PHASE:PsGeometryMissing', ...
        'ps%d.mat and la%d.mat in %s have different numbers of PS.', ...
        version.psver,version.psver,workDir);
end
[matched,index] = ismembertol([lon lat],psLonLat,1e-6,'ByRows',true,'DataScale',1);
geometry.incidenceDeg = NaN(numel(lon),1);
geometry.incidenceDeg(matched) = incidence(index(matched));
geometry.headingDeg = double(parms.heading);
geometry.matched = matched;
[geometry.lookSide,geometry.lookSideSource] = phase_stamps.lookSide(workDir);
end
