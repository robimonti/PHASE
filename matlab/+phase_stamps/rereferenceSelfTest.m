function rereferenceSelfTest()
%REREFERENCESELFTEST Self-test of the re-referencing of PSI exports.
%   phase_stamps.rereferenceSelfTest() builds a synthetic export with a
%   stable area A (current reference), an area B moving at 3 mm/year and a
%   dispersed area C, then checks the export round trip, the arithmetic of
%   phase_stamps.rereference, the suggested areas, the new export files
%   (original untouched) and the reference read back by PHASE Model.
rng(7);
centreA = [12.00 45.00]; centreB = [12.02 45.00]; centreC = [11.98 45.00];
n = 30;
[lonA,latA] = cluster(centreA,n); [lonB,latB] = cluster(centreB,n); [lonC,latC] = cluster(centreC,n);
lon = [lonA; lonB; lonC]; lat = [latA; latB; latC];
velocity = [0.1*sin((1:n)'); 3 + 0.1*cos((1:n)'); 10*rand(n,1) - 5];
timeDays = 0:12:720;
displacement = velocity * (timeDays/365.25) + 2*sin(2*pi*timeDays/365.25) + 0.5*randn(3*n,numel(timeDays));
displacement(:,1) = 0;
% Like StaMPS, the export is referred to area A: zero mean there.
displacement = displacement - mean(displacement(1:n,:),1);
velocity = velocity - mean(velocity(1:n));
series = struct('lon',lon,'lat',lat,'velocity',velocity,'timeDays',timeDays,'displacement',displacement);

workDir = tempname; exportFolder = fullfile(workDir,'EXPORT'); mkdir(exportFolder);
cleanup = onCleanup(@()rmdir(workDir,'s')); %#ok<NASGU>

% Export round trip, CSV and XLSX, with the parsing of PHASE Model.
paths = phase_stamps.writeSeriesExport(exportFolder,'synthetic',series);
for source = {paths.csv, paths.xlsx}
    loaded = phase_stamps.readSeriesExport(source{1});
    assert(isequal(loaded.pointId,(1:3*n)'),'Point numbers changed in %s.',source{1});
    assert(max(abs(loaded.lon - lon)) < 1e-9 && max(abs(loaded.lat - lat)) < 1e-9, ...
        'Coordinates changed in %s.',source{1});
    assert(max(abs(loaded.velocity - velocity)) < 1e-9,'Velocities changed in %s.',source{1});
    assert(max(abs(loaded.timeDays - timeDays)) < 1e-9,'Epochs changed in %s.',source{1});
    assert(max(abs(loaded.displacement(:) - displacement(:))) < 1e-9, ...
        'Displacements changed in %s.',source{1});
end
% PHASE Model (ProcessingEngine, step 2.1) reads the export with readmatrix,
% takes the epochs from row 2 and the PS from rows 3+: check both formats.
modelRead = {readmatrix(paths.xlsx), readmatrix(paths.csv,'DecimalSeparator',',')};
formats = {'XLSX','CSV'};
modelReport = '';
for k = 1:2
    values = modelRead{k};
    ok = size(values,1) == 3*n + 2 && size(values,2) == 4 + numel(timeDays) && ...
        max(abs(values(2,5:end) - timeDays)) < 1e-9 && ...
        max(abs(values(3:end,5:end) - displacement),[],'all') < 1e-9;
    if ~ok
        rows = min(3,size(values,1)); columns = min(6,size(values,2));
        modelReport = sprintf(['%s\n%s read by Model: size %s, expected %s; first cells %s; ' ...
            'expected epochs %s and first PS %s'],modelReport,formats{k}, ...
            mat2str(size(values)),mat2str([3*n+2, 4+numel(timeDays)]), ...
            mat2str(values(1:rows,1:columns),6),mat2str(timeDays(1:3)), ...
            mat2str([1 lon(1) lat(1) velocity(1) displacement(1,1:2)],6));
    end
end
assert(isempty(modelReport),'PHASE Model would misread the export:%s',modelReport);

% Arithmetic: refer to B, then back to A.
areaA = struct('type','circle','centerLonLat',centreA,'radiusM',150);
areaB = struct('type','circle','centerLonLat',centreB,'radiusM',150);
[toB, infoB] = phase_stamps.rereference(series,areaB);
assert(infoB.pointCount == n && infoB.excludedCount == 0);
assert(abs(mean(toB.velocity(n+1:2*n))) < 1e-10,'Area B must have zero mean velocity.');
assert(max(abs(mean(toB.displacement(n+1:2*n,:),1))) < 1e-10,'Area B must have zero mean displacement.');
assert(abs(mean(toB.velocity(1:n)) + 3) < 0.15,'Area A must move at about -3 mm/year relative to B.');
assert(abs(infoB.velocityShift - 3) < 0.15 && infoB.velocityDispersion < 0.3);
assert(abs(infoB.seriesVelocity - 3) < 0.3,'Rate of the mean series of B.');
assert(isempty(infoB.warnings));
back = phase_stamps.rereference(toB,areaA);
assert(max(abs(back.displacement(:) - displacement(:))) < 1e-9 && ...
    max(abs(back.velocity - velocity)) < 1e-9,'Referring back to A must restore the export.');
polygonB = struct('type','polygon','lonlat',[centreB + [-0.003 -0.003]; centreB + [0.003 -0.003]; ...
    centreB + [0.003 0.003]; centreB + [-0.003 0.003]]);
[~,infoPolygon] = phase_stamps.rereference(series,polygonB);
assert(infoPolygon.pointCount == n,'Polygonal area.');

% Anomalous reference PS: reported, and excluded on request.
outlierSeries = series; outlierSeries.velocity(n+1) = 40;
[~,infoKept] = phase_stamps.rereference(outlierSeries,areaB);
assert(infoKept.excludedCount == 0 && abs(infoKept.velocityShift - infoB.velocityShift) > 1);
[~,infoExcluded] = phase_stamps.rereference(outlierSeries,areaB,struct('excludeOutliers',true));
assert(infoExcluded.excludedCount == 1 && infoExcluded.pointCount == n - 1);
dispersed = struct('type','circle','centerLonLat',centreC,'radiusM',150);
[~,infoC] = phase_stamps.rereference(series,dispersed);
assert(any(contains(infoC.warnings,'dispersed')),'A dispersed area must be reported.');
empty = struct('type','circle','centerLonLat',[12.5 45.5],'radiusM',50);
mustFail(@()phase_stamps.rereference(series,empty),'PHASE:ReferenceTooFewPoints');

% Suggested areas: the two stable clusters, about 3 mm/year apart.
[candidates, sensitivity] = phase_stamps.referenceCandidates(series,200,2,struct('minPoints',25));
assert(numel(candidates) == 2,'Two candidate areas expected.');
for k = 1:2
    [x,y] = phase_stamps.localMetres([centreA(1) centreB(1)],[centreA(2) centreB(2)],candidates(k).centerLonLat);
    assert(min(hypot(x,y)) < 300,'Candidate %d is not on a stable cluster.',k);
    assert(candidates(k).velocityDispersion < 0.3);
end
assert(abs(sensitivity.velocitySpread - 3) < 0.5,'Velocity spread between A and B.');

% New export next to the original, which stays byte-identical.
originalCsv = readBytes(paths.csv); originalXlsx = readBytes(paths.xlsx);
phase_project.writeJson(fullfile(exportFolder,'synthetic_series.json'),struct('valueType','v-do'));
first = phase_stamps.createReferencedExport(workDir,'synthetic',areaB);
second = phase_stamps.createReferencedExport(workDir,'synthetic',areaB);
assert(strcmp(first.name,'synthetic_ref01') && strcmp(second.name,'synthetic_ref02'));
assert(isfile(first.csv) && isfile(first.xlsx) && isfile(first.json));
assert(isempty(first.published),'Outside a project nothing is published.');
assert(isequal(readBytes(paths.csv),originalCsv) && isequal(readBytes(paths.xlsx),originalXlsx), ...
    'The original export must not change.');
written = phase_stamps.readSeriesExport(first.csv);
assert(max(abs(written.velocity - toB.velocity)) < 1e-9);
metadata = jsondecode(fileread(first.json));
assert(strcmp(metadata.valueType,'v-do') && metadata.reference.pointCount == n);
assert(strcmp(metadata.reference.sourceExport,'synthetic'));
assert(isequal(phase_stamps.listSeriesExports(workDir,'synthetic'), ...
    {'synthetic','synthetic_ref01','synthetic_ref02'}),'Derived exports listing.');
mustFail(@()phase_stamps.createReferencedExport(workDir,'synthetic',areaB, ...
    struct('name','synthetic')),'PHASE:DerivedExportName');

% PHASE Model reads the new area for the new export, the StaMPS one otherwise.
[centre, radius] = phase_model.exportReference(first.csv);
assert(max(abs(centre - centreB)) < 1e-12 && radius == 150);
ref_centre_lonlat = centreA; ref_radius = 150; %#ok<NASGU>
save(fullfile(workDir,'input_StaMPS.mat'),'ref_centre_lonlat','ref_radius');
[centre, radius] = phase_model.exportReference(paths.csv);
assert(max(abs(centre - centreA)) < 1e-12 && radius == 150);
ref_centre_lonlat = [0 0]; %#ok<NASGU>
save(fullfile(workDir,'input_StaMPS.mat'),'ref_centre_lonlat','ref_radius');
[centre, radius] = phase_model.exportReference(paths.csv);
assert(all(isnan(centre)) && isnan(radius),'Whole-area StaMPS reference has no circle.');
fprintf('phase_stamps.rereferenceSelfTest passed.\n');
end

function [lon,lat] = cluster(centre,n)
% N points uniformly inside 100 m of CENTRE.
radius = 100*sqrt(rand(n,1)); angle = 2*pi*rand(n,1);
lon = centre(1) + rad2deg(radius.*cos(angle)/(6371000*cosd(centre(2))));
lat = centre(2) + rad2deg(radius.*sin(angle)/6371000);
end

function bytes = readBytes(pathValue)
fid = fopen(pathValue,'r'); bytes = fread(fid,Inf,'uint8=>uint8'); fclose(fid);
end

function mustFail(action,identifier)
try
    action();
catch ME
    assert(strcmp(ME.identifier,identifier),'Expected %s, got %s: %s',identifier,ME.identifier,ME.message);
    return
end
error('PHASE:SelfTest','Expected error %s was not raised.',identifier);
end
