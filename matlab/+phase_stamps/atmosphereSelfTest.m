function atmosphereSelfTest()
%ATMOSPHERESELFTEST Self-test of the atmospheric-correction assessment (7.5).
%   phase_stamps.atmosphereSelfTest() checks, on synthetic data:
%     - atmosphereAreas: masks, refusal of overlapping or flat linear
%       estimation areas, warnings (whole AOI, extrapolation, few
%       evaluation PS), no linear checks for ERA5;
%     - assessAtmosphere: dispersion, correlation and height slope per
%       acquisition, status, velocity/annual-amplitude changes;
%     - atmosphereView: map layers, clamping of epoch and PS;
%     - exportAtmosphere: tables (column names) and figure files;
%     - acquisitionTimes: SNAP first_line_time and the UTC fallback;
%     - repairTrainCompatibility: patch of the TRAIN aps_linear anchors,
%       backup, idempotence and refusal of an unknown file.
%   No StaMPS, TRAIN or network access is needed.

rng(7);

%% Synthetic PS: 400 points on a 1 x 1 degree square, heights 100-1000 m.
n = 400;
lonlat = [rand(n,1) rand(n,1)];
height = 100 + 900*rand(n,1);
estimation = [0 0; 0.5 0; 0.5 1; 0 1];     % west half
validation = [0.5 0; 1 0; 1 1; 0.5 1];     % east half
cfg = struct('tropo_method','a_linear', ...
    'atmosphere_estimation_polygon',estimation, ...
    'atmosphere_validation_polygon',validation);

%% atmosphereAreas
areas = phase_stamps.atmosphereAreas(cfg,lonlat,height);
assert(isequal(areas.estimation,lonlat(:,1) < 0.5) && isequal(areas.validation,lonlat(:,1) > 0.5), ...
    'Area masks do not match the polygons.');
% Only the extrapolation warning may appear (evaluation PS higher or lower
% than every estimation PS).
assert(all(contains(areas.warnings,'extrapolated')), 'Disjoint areas with enough PS: unexpected warning.');
assert((areas.outsideHeightCount > 0) == ~isempty(areas.warnings), 'Extrapolation warning and count disagree.');
overlap = cfg;
overlap.atmosphere_validation_polygon = [0.4 0; 1 0; 1 1; 0.4 1];
mustFail(@()phase_stamps.atmosphereAreas(overlap,lonlat,height),'PHASE:AtmosphereOverlap');
flat = cfg;
mustFail(@()phase_stamps.atmosphereAreas(flat,lonlat,500 + 0*height),'PHASE:AtmosphereEstimation');
whole = cfg;
whole.atmosphere_estimation_polygon = zeros(0,2);
whole.atmosphere_validation_polygon = zeros(0,2);
warnings = phase_stamps.atmosphereAreas(whole,lonlat,height).warnings;
assert(any(contains(warnings,'entire AOI')) && any(contains(warnings,'Fewer than 10')), ...
    'Whole-AOI and missing-evaluation warnings expected.');
low = height;
low(lonlat(:,1) < 0.5) = min(150,low(lonlat(:,1) < 0.5));   % estimation PS below 150 m
lowAreas = phase_stamps.atmosphereAreas(cfg,lonlat,low);
heightRange = [min(low(lonlat(:,1) < 0.5)) max(low(lonlat(:,1) < 0.5))];
assert(lowAreas.outsideHeightCount == nnz(low < heightRange(1) | low > heightRange(2)) && ...
    any(contains(lowAreas.warnings,'extrapolated')), 'Extrapolation warning expected.');
era5 = overlap;
era5.tropo_method = 'a_era5';
phase_stamps.atmosphereAreas(era5,lonlat,500 + 0*height);   % no linear checks

%% assessAtmosphere: stratified signal of S(k) mm/km removed by the correction.
m = 40;
days = 737000 + 12*(0:m-1);
s = 6 + randn(1,m);                                % mm/km per acquisition
noise = 0.3*randn(n,m);
before = noise + (height/1000)*s;
after = noise;
removed = before - after;
report = phase_stamps.assessAtmosphere(before,after,removed,lonlat,days,height,cfg);
metrics = report.metrics;
assert(isequal(size(metrics),[m 9]) && isequal(metrics(:,1),days(:)), 'Metrics must be M x 9, dates first.');
assert(all(report.evaluationCounts == nnz(areas.validation)), 'Evaluation counts.');
v = areas.validation;
expected = polyfit(height(v),before(v,5),1);
assert(abs(metrics(5,8) - 1000*expected(1)) < 1e-9, 'Height slope must be the least-squares slope in mm/km.');
assert(max(abs(metrics(:,8) - s(:))) < 0.6 && max(abs(metrics(:,9))) < 0.6, 'Height slope before/after.');
assert(all(metrics(:,4) > 0.9) && all(abs(metrics(:,5)) < 0.3), 'Height correlation before/after.');
assert(all(metrics(:,3) < metrics(:,2)) && strcmp(report.status,'Lower dispersion on evaluation area'), ...
    'Dispersion must decrease.');
assert(max(abs(metrics(:,6) - sqrt(mean(removed.^2,1))')) < 1e-12, 'Removed RMS over all PS.');

% A pure trend removed: velocity change exact, annual amplitude unchanged.
t = (days - days(1))/365.25;
trend = before - 2*t;
changes = phase_stamps.assessAtmosphere(before,trend,before - trend,lonlat,days,height,cfg).changes;
assert(max(abs(changes(:,1) + 2)) < 1e-9 && max(abs(changes(:,2))) < 1e-9, 'Velocity/amplitude changes.');

% Without an evaluation area: no metrics, insufficient evidence.
none = whole;
none.tropo_method = 'a_gacos';
empty = phase_stamps.assessAtmosphere(before,after,removed,lonlat,days,height,none);
assert(strcmp(empty.status,'Insufficient evidence') && all(isnan(empty.metrics(:,2))), ...
    'An empty evaluation area gives no evidence.');

%% atmosphereView
report.corrected = struct('lonlat',lonlat,'displacement',after);
report.before = before;
report.cfg = cfg;
report.comparisonKind = 'export subtraction only (same correction-on processing history)';
report.independentBranch = false;
view = phase_stamps.atmosphereView(report,'pipeline',999,0);
assert(view.epoch == m && view.point == 1, 'Epoch and PS must be clamped.');
assert(size(view.points,2) == 4 && max(abs(view.points(:,3) - (before(:,m) - after(:,m)))) < 1e-12, ...
    'Pipeline layer values.');
view = phase_stamps.atmosphereView(report,'removed',3,10);
assert(max(abs(view.points(:,3) - removed(:,3))) < 1e-12 && isequal(view.after,after(10,:)), 'Removed layer.');
mustFail(@()phase_stamps.atmosphereView(report,'unknown',1,1),'PHASE:AtmosphereLayer');

%% exportAtmosphere (outside a PHASE project nothing is published)
report.cfg.ref_centre_lonlat = [0.5 0.5];
report.cfg.ref_radius = 100;
workDir = tempname;
mkdir(fullfile(workDir,'EXPORT'));
cleanup = onCleanup(@()rmdir(workDir,'s')); %#ok<NASGU>
folder = phase_stamps.exportAtmosphere(workDir,report);
table = readtable(fullfile(folder,'acquisition_metrics.csv'));
assert(isequal(table.Properties.VariableNames, {'Date','BeforeMADmm','AfterMADmm', ...
    'BeforeHeightCorrelation','AfterHeightCorrelation','RemovedRMSmm','EvaluationRMSChangeMm', ...
    'BeforeHeightSlopeMmPerKm','AfterHeightSlopeMmPerKm','EvaluationPS'}) && size(table,1) == m, ...
    'acquisition_metrics.csv columns.');
assert(isequal(datetime(table.Date),datetime(report.days(:),'ConvertFrom','datenum')), ...
    'acquisition_metrics.csv dates.');
sensitivity = readtable(fullfile(folder,'deformation_sensitivity.csv'));
assert(isequal(sensitivity.Point,(1:size(sensitivity,1))') && ...
    size(sensitivity,1) == size(report.changes,1),'deformation_sensitivity.csv points.');
assert(isfile(fullfile(folder,'assessment.json')));
assert(isfile(fullfile(workDir,'EXPORT','figures','atmospheric_assessment.png')));

%% acquisitionTimes
project = fullfile(workDir,'project');
mkdir(fullfile(project,'slaves'));
writeText(fullfile(project,'slaves','S1_20210503_split.dim'), ...
    ['<Dimap_Document><MDATTR name="first_line_time" type="ascii">03-MAY-2021 05:17:33.123456</MDATTR>' ...
    '</Dimap_Document>']);
times = struct('project_path',project,'utc_time','05:18');
[utc,sources] = phase_stamps.acquisitionTimes(times,datenum([2021 5 3; 2021 5 15]));
assert(strcmp(utc{1},'2021-05-03T05:17:33.123456Z') && startsWith(sources{1},'SNAP '), 'SNAP time.');
assert(strcmp(utc{2},'2021-05-15T05:18:00Z') && contains(sources{2},'Configured'), 'UTC fallback.');

%% repairTrainCompatibility on the anchors of the pinned TRAIN aps_linear.m
train = fullfile(workDir,'TRAIN');
mkdir(fullfile(train,'matlab'));
file = fullfile(train,'matlab','aps_linear.m');
original = strjoin({ ...
    'if strcmpi(non_defo_flag,''y'')', ...
    '    ixnon_points=[1:size(hgt,1)]'';', ...
    '    ixnon_points=ixnon_points(ix_points);', ...
    'end', ...
    'for k=1:n_dates', ...
    '    A = [hgt(ix_points) ones([length(ix_points) 1])];', ...
    'end'},newline);
writeText(file,original);
assert(phase_stamps.repairTrainCompatibility(train), 'The TRAIN file must be patched.');
patched = fileread(file);
assert(contains(patched,'ixnon_points=setdiff(ixnon_points,ix_points);') && ...
    ~contains(patched,'ixnon_points=ixnon_points(ix_points);'), 'Stable-area mask not fixed.');
guard = strfind(patched,'% PHASE: require a finite, identifiable stable-area fit');
fit = strfind(patched,'A = [hgt(ix_points)');
assert(isscalar(guard) && isscalar(fit) && guard < fit, 'Guard must precede the fit.');
assert(strcmp(fileread([file '.phase-original']),original), 'Original must be kept.');
assert(~phase_stamps.repairTrainCompatibility(train), 'A second repair must change nothing.');
writeText(file,'function aps_linear');
mustFail(@()phase_stamps.repairTrainCompatibility(train),'PHASE:TrainCompatibility');
end

function writeText(path,text)
%WRITETEXT Write TEXT to PATH.
fid = fopen(path,'w');
assert(fid > 0, 'Cannot write %s.',path);
fprintf(fid,'%s',text);
fclose(fid);
end

function mustFail(action,identifier)
%MUSTFAIL Assert that ACTION raises an error with IDENTIFIER.
try
    action();
catch ME
    assert(strcmp(ME.identifier,identifier), 'Expected %s, got %s: %s',identifier,ME.identifier,ME.message);
    return
end
error('PHASE:SelfTest','Expected error %s was not raised.',identifier);
end
