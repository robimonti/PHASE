function geometrySelfTest()
%GEOMETRYSELFTEST Self-test of the line-of-sight geometry of PSI exports.
%   phase_project.geometrySelfTest() checks:
%     - phase_project.losVector against hand-computed vectors, and that an
%       ascending/descending pair recovers a known east/up displacement;
%     - phase_stamps.writeSeriesGeometry and phase_project.readSeriesGeometry
%       on a synthetic export (direct file, a derived export through
%       sourceExport, and a StaMPS folder for an export without file);
%     - phase_project.pointGeometry (exact at PS, plane elsewhere).

% Unit vectors: a Sentinel-1-like ascending track (heading 348, looking
% east-north-east) sees the satellite to the west-south-west and above.
v = phase_project.losVector(39,348);
expected = [-sind(39)*cosd(348) sind(39)*sind(348) cosd(39)];
assert(max(abs(v - expected)) < 1e-12 && abs(norm(v) - 1) < 1e-12,'Ascending LOS vector is wrong.');
assert(v(1) < 0 && v(2) < 0 && v(3) > 0,'Ascending LOS vector points the wrong way.');
d = phase_project.losVector(39,192);
assert(d(1) > 0 && d(3) > 0,'Descending LOS vector points the wrong way.');
left = phase_project.losVector(39,348,'left');
assert(max(abs(left(1:2) + v(1:2))) < 1e-12 && abs(left(3) - v(3)) < 1e-12,'Left-looking vector is wrong.');
assert(strcmp(phase_project.orbitDirection(350.08),'ascending') && ...
    strcmp(phase_project.orbitDirection(191.5),'descending'),'Orbit direction is wrong.');

% Uplift (pure up) is positive on both tracks; eastward motion has opposite
% signs; ascending + descending recover east and up when north is zero.
trueEU = [3; -7];                               % mm east, mm up
A = [v([1 3]); d([1 3])];
assert(max(abs(A\(A*trueEU) - trueEU)) < 1e-9,'East/up are not recovered.');
assert(all(phase_project.losVector([39 39],[348 192])*[0;0;1] > 0),'Uplift must be positive.');

% Synthetic export and its geometry.
rng(11);
n = 25;
lon = 9.48 + 0.07*rand(n,1); lat = 45.29 + 0.04*rand(n,1);
incidence = 37.3 + 3*(lon - 9.48) + 0.2*(lat - 45.29);
series = struct('lon',lon,'lat',lat,'velocity',randn(n,1),'timeDays',0:12:120, ...
    'displacement',randn(n,11),'pointId',(1:n)');
workDir = tempname; mkdir(workDir);
cleanup = onCleanup(@()rmdir(workDir,'s'));
exportFolder = fullfile(workDir,'EXPORT');
phase_stamps.writeSeriesExport(exportFolder,'run',series);
summary = phase_stamps.writeSeriesGeometry(exportFolder,'run',series.pointId,lon,lat,incidence,350.08);
assert(strcmp(summary.orbit,'ascending') && summary.pointsWithGeometry == n,'Geometry summary is wrong.');
phase_project.writeJson(fullfile(exportFolder,'run_series.json'),struct('geometry',summary));

loaded = phase_project.readSeriesGeometry(fullfile(exportFolder,'run.csv'),phase_project.readSeriesExport(fullfile(exportFolder,'run.csv')));
assert(loaded.available && strcmp(loaded.source,'file'),'Geometry file not read.');
assert(max(abs(loaded.incidenceDeg - incidence)) < 1e-9 && abs(loaded.headingDeg - 350.08) < 1e-9, ...
    'Geometry changed through the file.');

assert(strcmp(loaded.lookSide,'right'),'Right-looking geometry read as left.');

% The descending metadata is derived from StaMPS heading, independently of the dataset name.
dsc = phase_stamps.writeSeriesGeometry(exportFolder,'dsc',series.pointId,lon,lat,incidence,190);
phase_project.writeJson(fullfile(exportFolder,'dsc_series.json'),struct('geometry',dsc));
headingTable = readtable(fullfile(exportFolder,'dsc_geometry.csv'));
assert(strcmp(dsc.orbit,'descending') && all(headingTable.heading_deg == 190));

% A left-looking export keeps its side: from _series.json, and from the
% los_* vectors when the metadata is missing.
leftSummary = phase_stamps.writeSeriesGeometry(exportFolder,'leftrun',series.pointId,lon,lat,incidence,350.08,'left');
phase_stamps.writeSeriesExport(exportFolder,'leftrun',series);
phase_project.writeJson(fullfile(exportFolder,'leftrun_series.json'),struct('geometry',leftSummary));
leftLoaded = phase_project.readSeriesGeometry(fullfile(exportFolder,'leftrun.csv'),series);
assert(strcmp(leftSummary.lookSide,'left') && strcmp(leftLoaded.lookSide,'left'), ...
    'Left look side lost through _series.json.');
delete(fullfile(exportFolder,'leftrun_series.json'));
leftLoaded = phase_project.readSeriesGeometry(fullfile(exportFolder,'leftrun.csv'),series);
assert(strcmp(leftLoaded.lookSide,'left'),'Left look side not recovered from the LOS vectors.');
rows = readtable(fullfile(exportFolder,'leftrun_geometry.csv'));
assert(max(abs([rows.los_east rows.los_north rows.los_up] - ...
    phase_project.losVector(incidence,350.08,'left')),[],'all') < 1e-9,'Left LOS vectors are wrong.');

% A derived export without its own file finds the source geometry.
phase_stamps.writeSeriesExport(exportFolder,'run_ref01',series);
phase_project.writeJson(fullfile(exportFolder,'run_ref01_series.json'), ...
    struct('reference',struct('sourceExport','run')));
derived = phase_project.readSeriesGeometry(fullfile(exportFolder,'run_ref01.csv'),series);
assert(derived.available && max(abs(derived.incidenceDeg - incidence)) < 1e-9,'Derived export geometry not found.');

% An export of an earlier version (no file) uses the StaMPS folder.
delete(fullfile(exportFolder,'run_geometry.csv'));
psver = 2; lonlat = [lon lat]; la = deg2rad(incidence); heading = 350.08;
save(fullfile(workDir,'psver.mat'),'psver');
save(fullfile(workDir,'ps2.mat'),'lonlat');
save(fullfile(workDir,'la2.mat'),'la');
save(fullfile(workDir,'parms.mat'),'heading');
older = phase_project.readSeriesGeometry(fullfile(exportFolder,'run.csv'),series);
assert(older.available && strcmp(older.source,'stamps') && ...
    max(abs(older.incidenceDeg - incidence)) < 1e-9,'StaMPS geometry not used.');

% Output points: exact at PS, plane elsewhere (the synthetic field is a plane).
grid = [9.50 45.30; 9.52 45.31];
atPoints = phase_project.pointGeometry(lon,lat,incidence,[lon(1:3); grid(:,1)],[lat(1:3); grid(:,2)]);
expectedAt = [incidence(1:3); 37.3 + 3*(grid(:,1) - 9.48) + 0.2*(grid(:,2) - 45.29)];
assert(max(abs(atPoints - expectedAt)) < 1e-9,'Incidence at output points is wrong.');

none = phase_project.readSeriesGeometry(fullfile(tempdir,'phase-missing-export.csv'),series);
assert(~none.available && strcmp(none.source,'none'),'A missing geometry must be reported as unavailable.');
end
