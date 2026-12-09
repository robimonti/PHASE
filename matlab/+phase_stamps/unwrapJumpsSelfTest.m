function unwrapJumpsSelfTest()
%UNWRAPJUMPSSELFTEST Self-test of the unwrapping-jump detection and correction.
%   phase_stamps.unwrapJumpsSelfTest() builds a synthetic Sentinel-1
%   export (1500 PS over 3 x 3 km, 2 mm noise, master at epoch 41) with:
%     A - a single wrong epoch (71, +1 cycle) in a disc of 200 m,
%     B - a step of -1 cycle before the master (epochs 1-20) in a square,
%     C - a real movement from epoch 101 that fades out (Gaussian bowl),
%   then checks the groups found, their classification, the correction
%   (series restored exactly, master still zero, velocities changed by the
%   rate of the correction), the refusal to correct C, the absence of
%   groups on noise alone, and the corrected export files.
rng(11);
h = 27.7;
n = 1500;
x = 3000*rand(n,1); y = 3000*rand(n,1);
lon = 12 + rad2deg(x/(6371000*cosd(45))); lat = 45 + rad2deg(y/6371000);
timeDays = 0:12:1452; m = numel(timeDays); master = 41;
velocity = 3*randn(n,1);
clean = velocity*(timeDays - timeDays(master))/365.25 + ...
    4*rand(n,1)*sin(2*pi*timeDays/365.25) + 2*randn(n,m);
bowl = exp(-((x-2400).^2 + (y-700).^2)/(2*250^2));
clean(:,101:end) = clean(:,101:end) + 1.2*h*bowl;   % C: real movement
clean = clean - clean(:,master);
inA = hypot(x-600,y-600) < 200;
inB = abs(x-1700) < 200 & abs(y-1700) < 200;
observed = clean;
observed(inA,71) = observed(inA,71) + h;             % A: wrong epoch
observed(inB,1:20) = observed(inB,1:20) + h;         % B: step before master
series = struct('pointId',(1:n)','lon',lon,'lat',lat,'velocity',velocity, ...
    'timeDays',timeDays,'displacement',observed);

% Detection and classification.
detection = phase_stamps.detectUnwrapJumps(series,h);
groups = detection.groups;
types = {groups.type}; epochs = [groups.epochIndex]; status = {groups.status};
a = find(strcmp(types,'epoch') & epochs == 71);
b = find(strcmp(types,'step') & epochs == 21);
c = find(epochs == 101);
assert(isscalar(a) && strcmp(status{a},'correct') && groups(a).cycles == 1, 'Wrong epoch A not found.');
assert(isscalar(b) && strcmp(status{b},'confirm') && groups(b).cycles == -1, 'Step B not found as an abrupt step.');
assert(~isempty(c) && all(strcmp(status(c),'deformation')), 'Movement C must be classified as deformation.');
assert(numel(groups) == 2 + numel(c), 'Unexpected groups were found.');
assert(all(inA(groups(a).pointIndices)) && groups(a).pointCount >= 0.8*nnz(inA), 'Group A members.');
assert(all(inB(groups(b).pointIndices)) && groups(b).pointCount >= 0.8*nnz(inB), 'Group B members.');

% Correction: series restored, master zero, velocity changed by the rate.
[corrected, applied] = phase_stamps.correctUnwrapJumps(series,detection,[groups(a).id groups(b).id]);
fixed = [groups(a).pointIndices groups(b).pointIndices];
assert(max(abs(corrected.displacement(fixed,:) - clean(fixed,:)),[],'all') < 1e-9, ...
    'The corrected series must equal the series without jumps.');
assert(all(corrected.displacement(:,master) == 0), 'The master epoch must stay zero.');
untouched = setdiff(1:n,fixed);
assert(isequal(corrected.displacement(untouched,:),observed(untouched,:)), 'Other PS must not change.');
correctionB = zeros(1,m); correctionB(1:20) = -h;
rateB = [ones(m,1) timeDays(:)/365.25] \ correctionB(:);
assert(abs(applied(2).velocityChange - rateB(2)) < 1e-12 && ...
    max(abs(corrected.velocity(groups(b).pointIndices) - velocity(groups(b).pointIndices) - rateB(2))) < 1e-12);
mustFail(@()phase_stamps.correctUnwrapJumps(series,detection,groups(c(1)).id),'PHASE:UnwrapGroup');

% Noise alone gives no group.
quiet = series;
quiet.displacement = clean - clean(:,master);
quiet.displacement(:,101:end) = quiet.displacement(:,101:end) - 1.2*h*bowl;
assert(isempty(phase_stamps.detectUnwrapJumps(quiet,h).groups), 'False groups on noise alone.');

% Corrected export next to the original.
workDir = tempname; mkdir(fullfile(workDir,'EXPORT'));
cleanup = onCleanup(@()rmdir(workDir,'s')); %#ok<NASGU>
phase_stamps.writeSeriesExport(fullfile(workDir,'EXPORT'),'syn',series);
phase_project.writeJson(fullfile(workDir,'EXPORT','syn_series.json'), ...
    struct('valueType','v-do','wavelengthM',2*h/1000));
assert(abs(phase_stamps.exportHalfWavelength(workDir,'syn') - h) < 1e-12);
result = phase_stamps.createUnwrapCorrectedExport(workDir,'syn',[groups(a).id groups(b).id]);
assert(strcmp(result.name,'syn_unw01') && isfile(result.csv) && isfile(result.json));
written = phase_project.readSeriesExport(result.csv);
assert(max(abs(written.displacement(fixed,:) - clean(fixed,:)),[],'all') < 1e-6);
metadata = jsondecode(fileread(result.json));
assert(numel(metadata.unwrapCorrection.applied) == 2 && metadata.wavelengthM == 2*h/1000);
assert(numel(metadata.unwrapCorrection.notApplied) == numel(c));
assert(any(strcmp(phase_stamps.listSeriesExports(workDir,'syn'),'syn_unw01')));
fprintf('phase_stamps.unwrapJumpsSelfTest passed.\n');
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
