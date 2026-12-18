function selfTest()
%SELFTEST Self-test of the ascending/descending (and 3D) combination.
%   phase_combine.selfTest() builds synthetic Displacement Modeling results
%   on one 2D grid: known east, north and up motion, linear in time and
%   space, seen by Sentinel-1-like ascending and descending geometries
%   sampled on different dates, and checks that:
%     - two geometries recover east and up exactly when north is zero;
%     - a third, left-looking geometry recovers north too (3D);
%     - right-looking geometries only keep north out (2D) and report how
%       north leaks into east and up;
%     - two ascending models are refused;
%     - a model on shifted nodes is interpolated, with a warning;
%     - the written series read back with phase_project.readSeriesExport.
[x,y] = meshgrid(500000:50:500550,5000000:50:5000450);
grid = struct('gridResolution',50,'gridSize',size(x),'gridOrigin',[500000 5000000]);
xy = [x(:) y(:)];
lonlat = [9.5 + (xy(:,1) - 500000)/78000, 45.3 + (xy(:,2) - 5000000)/111000];
% Ground velocity (mm/year), linear in space: [east north up].
withNorth = @(p) [2 + 0.004*(p(:,1) - 500000), -1.5 + 0.002*(p(:,2) - 5000000), -8 + 0.006*(p(:,2) - 5000000)];
noNorth = @(p) withNorth(p) .* [1 0 1];
truth = @(t) withNorth(xy) .* (t/365.25);

ascending = synthetic('asc',datetime(2024,1,3),xy,lonlat,grid,37.5,350.1,'right',noNorth);
descending = synthetic('dsc',datetime(2024,1,8),xy,lonlat,grid,40.2,191.6,'right',noNorth);

for family = {'temporal','temporal&NNI'}
    invalid = rmfield(descending,'covariance');
    invalid.procType = family{1};
    report = phase_combine.check({ascending,invalid});
    messages = string({report.messages.text});
    assert(~report.ok && any(contains(messages,'needs a space-time model')) && ...
        ~any(contains(messages,'Rerun Displacement Modeling')));
end
unverified = descending;
unverified.lookSideVerified = false;
report = phase_combine.check({ascending,unverified});
assert(~report.ok && any(contains(string({report.messages.text}),'Right-looking or Left-looking')));

% A 48-day span supports five 12-day predictions, but velocities need a warning.
short = descending;
short.dates = descending.dates(1:5);
short.displacement = short.displacement(:,1:5);
short.std = short.std(:,1:5);
short.covariance.sampleCount = numel(short.displacement);
short.covariance.covariance = speye(short.covariance.sampleCount);
shortResult = phase_combine.combine({ascending,short});
assert(numel(shortResult.dates)==5);
assert(any(contains(string({shortResult.report.messages.text}),'Short common period (48 days)')));
report = phase_combine.check({ascending,short},struct('stepDays',49));
assert(~report.ok && any(contains(string({report.messages.text}),'at least two common epochs')));

% Unknown circles and whole-area references are displayed per result.
whole = descending;
whole.referenceLonLat = [NaN NaN];
whole.referenceRadius = NaN;
whole.referenceArea = struct('type','whole');
report = phase_combine.check({ascending,whole},struct('allowDifferentReference',true));
messages = report.messages(strcmp({report.messages.level},'warning'));
assert(report.ok && any(contains(string({messages.text}),'dsc: whole processed area')));

% Two geometries, no north motion: exact east and up.
result = phase_combine.combine({ascending,descending});
assert(isscalar(unique(days(diff(result.dates)))), 'Epochs must be evenly spaced.');
assert(strcmp(result.mode,'2D') && isequal(result.components,{'east','up'}),'2D mode expected.');
t = days(result.dates - result.dates(1));
expected = truth(t(end));
assert(max(abs(result.displacement(:,end,1) - expected(:,1))) < 1e-9,'East not recovered.');
assert(max(abs(result.displacement(:,end,2) - expected(:,3))) < 1e-9,'Up not recovered.');
velocity = withNorth(xy);
assert(max(abs(result.velocity(:,2) - velocity(:,3))) < 1e-6,'Up velocity not recovered.');
assert(all(result.std(:,1,:) == 0,'all') && all(result.displacement(:,1,:) == 0,'all'), ...
    'The first epoch must be exactly zero, with zero standard deviation.');
assert(all(result.std(:,2:end,:) > 0,'all'),'Later standard deviations must be positive.');
% Independent source epochs: interpolate covariance, then difference.
A2=[phase_project.losVector(37.5,350.1,'right');phase_project.losVector(40.2,191.6,'right')];
B2=inv(A2(:,[1 3]));
vAsc=2*((7/12)^2+(5/12)^2);
expectedSigma=sqrt(diag(B2*diag([vAsc 2])*B2'));
assert(max(abs(squeeze(result.std(1,end,:))-expectedSigma))<1e-9,'Full propagated sigma is wrong.');

% North motion with right-looking geometries only: 2D, and the leakage
% reported is what really happens.
ascendingN = synthetic('asc',datetime(2024,1,3),xy,lonlat,grid,37.5,350.1,'right',withNorth);
descendingN = synthetic('dsc',datetime(2024,1,8),xy,lonlat,grid,40.2,191.6,'right',withNorth);
second = synthetic('asc2',datetime(2024,1,5),xy,lonlat,grid,44,350.1,'right',withNorth);
second.covariance.covariance=9*second.covariance.covariance;
second.std = 3*second.std;   % unequal weights: the leakage must use them
leaky = phase_combine.combine({ascendingN,descendingN,second});
assert(strcmp(leaky.mode,'2D'),'Right-looking geometries must not estimate north.');
predicted = expected(:,[1 3]) + leaky.northLeakage .* expected(:,2);
got = squeeze(leaky.displacement(:,end,:));
assert(max(abs(got - predicted),[],'all') < 1e-8,'North leakage is not what is reported.');
A3 = [A2; phase_project.losVector(44,350.1,'right')];
unweighted = (A3(:,[1 3]) \ A3(:,2))';
assert(max(abs(leaky.northLeakage(1,:) - unweighted)) > 1e-4, ...
    'The test needs weights that change the leakage.');

% A left-looking third geometry resolves north.
left = synthetic('left',datetime(2024,1,6),xy,lonlat,grid,35,350,'left',withNorth);
full = phase_combine.combine({ascendingN,descendingN,left});
assert(strcmp(full.mode,'3D') && isequal(full.components,{'east','north','up'}),'3D mode expected.');
for c = 1:3
    assert(max(abs(full.displacement(:,end,c) - expected(:,c))) < 1e-8,'3D component %d not recovered.',c);
end

% Different reference areas are refused unless explicitly accepted.
otherReference = descending; otherReference.referenceLonLat = [9.51 45.31];
report = phase_combine.check({ascending,otherReference});
assert(~report.ok && report.referenceDiffers,'Different references must be refused.');
report = phase_combine.check({ascending,otherReference},struct('allowDifferentReference',true));
assert(report.ok && any(strcmp({report.messages.level},'warning')), ...
    'Accepted different references must give a warning.');

% Two ascending geometries cannot separate east from up.
report = phase_combine.check({ascending,second});
assert(~report.ok,'Two ascending models must be refused.');

% Shifted nodes: interpolated with a warning; a linear field stays exact inside.
shifted = synthetic('dsc',datetime(2024,1,8),xy + [10 10],lonlat,grid,40.2,191.6,'right',noNorth);
report = phase_combine.check({ascending,shifted});
assert(report.ok && ~report.nodesMatch(2) && any(strcmp({report.messages.level},'warning')), ...
    'Shifted nodes must be interpolated with a warning.');
moved = phase_combine.combine({ascending,shifted});
inside = all(isfinite(moved.displacement(:,end,:)),3);
assert(nnz(inside) > 0.5*numel(inside) && ...
    max(abs(moved.displacement(inside,end,2) - expected(inside,3))) < 1e-6,'Interpolated nodes are wrong.');

% Writing and reading back.
folder = tempname; mkdir(folder);
cleanup = onCleanup(@() rmdir(folder,'s'));
out = phase_combine.write(result,folder);
record = jsondecode(fileread(fullfile(out,'combination.json')));
assert(strcmp(record.sources(1).referenceArea.type,'circle'));
uncertainty = jsondecode(fileread(fullfile(out,'combined_up_std_series.json')));
assert(contains(uncertainty.formalStandardDeviation,'conditional on the model settings'));
up = phase_project.readSeriesExport(fullfile(out,'combined_up.csv'));
assert(max(abs(up.displacement(:,end) - result.displacement(:,end,2))) < 1e-6,'Written up series differ.');
assert(isfile(fullfile(out,'combined_up.tif')) && isfile(fullfile(out,'combination.json')), ...
    'GeoTIFF or record missing.');

% readModel on a saved model.
modelFolder = fullfile(folder,'output_001');
mkdir(fullfile(modelFolder,'files','mat'));
modelSeries = rmfield(ascending,{'label','folder','name','project'});
save(fullfile(modelFolder,'files','mat','modelSeries.mat'),'modelSeries');
loaded = phase_combine.readModel(modelFolder);
assert(strcmp(loaded.orbit,'ascending') && isequal(loaded.xy,ascending.xy),'readModel failed.');
end

function model = synthetic(name,start,xy,lonlat,grid,incidence,heading,lookSide,velocity)
%SYNTHETIC A modelled LOS series for one geometry, sampled every 12 days.
%   VELOCITY is a function of the node coordinates giving [east north up]
%   in mm/year; the series starts at zero on the model's own first date.
dates = start + caldays(0:12:720);
t = days(dates - dates(1));
los = phase_project.losVector(incidence,heading,lookSide);
displacement = (velocity(xy)*los') .* (t/365.25);
model = struct('formatVersion',1,'projDim','2D','procType','spatialSTC','epsgCode',32632, ...
    'pointId',(1:size(xy,1))','lonlat',lonlat,'xy',xy,'dates',dates, ...
    'displacement',displacement,'std',ones(size(displacement)), ...
    'incidenceDeg',repmat(incidence,size(xy,1),1),'headingDeg',heading, ...
    'orbit',phase_project.orbitDirection(heading),'lookSide',lookSide, ...
    'sourceExport',[name '.csv'],'referenceLonLat',[9.5 45.3],'referenceRadius',200, ...
    'gridResolution',grid.gridResolution,'gridSize',grid.gridSize, ...
    'gridOrigin',[min(xy(:,1)) min(xy(:,2))], ...
    'quantity','line-of-sight displacement', ...
    'label',name,'folder','','name',name,'project','');
model.lookSideVerified=true;
model.covariance=struct('schema',1,'kind','dense','sampleCount',numel(displacement),'covariance',speye(numel(displacement)));
end
