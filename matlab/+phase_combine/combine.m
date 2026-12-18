function result = combine(models, options)
%COMBINE Resolve ground displacement and propagate its full error covariance.
%   RESULT = phase_combine.combine(MODELS, OPTIONS) combines independent LOS
%   models on common nodes and epochs. Each source supplies prediction-error
%   covariance factors, not only marginal standard deviations.
%
%   The same linear operator W applies spatial interpolation, time
%   interpolation and subtraction of the first epoch to both quantities:
%       d_referenced = W * d_source
%       C_referenced = W * C_source * W'
%   Per-epoch WLS then resolves east/up or east/north/up. Velocity errors
%   retain the covariance between ALL common epochs. Zero-variance inputs
%   are exact constraints, rather than observations with invented weights.
%
%   Covariance is conditional on the source engines' fitted parameters,
%   hyperparameter selections, outlier masks and geometry. No independence
%   is assumed between nodes or epochs of one model. Different tracks are
%   assumed independent. Dense covariance over the whole grid is not built.

if nargin < 2
    options = struct();
end
options = phase_combine.defaultOptions(options);
if isstruct(models)
    models = num2cell(models);
end
report = phase_combine.check(models, options);
if ~report.ok
    errors = report.messages(strcmp({report.messages.level}, 'error'));
    error('PHASE_Combine:notCombinable', '%s', errors(1).text);
end

first = models{1};
nNodes = size(first.xy, 1);
dates = report.commonStart:days(options.stepDays):report.commonEnd;
nEpochs = numel(dates);
if nEpochs < 2
    error('PHASE_Combine:epochs', ...
        'Choose a time step giving at least two common epochs.');
end
if strcmp(report.mode, '3D')
    columns = 1:3;
    components = {'east', 'north', 'up'};
else
    columns = [1 3];
    components = {'east', 'up'};
end
nComponents = numel(columns);

% Source operators use space-fastest ordering: all nodes of epoch 1, then
% all nodes of epoch 2. This is also the ordering of model.displacement(:).
prepared = prepareModels(models, first, dates, report.nodesMatch);
t = days(dates - dates(1)) / 365.25;
trendMap = [ones(nEpochs, 1), t(:)] \ eye(nEpochs);
slope = trendMap(2, :);

displacement = NaN(nNodes, nEpochs, nComponents);
sigma = displacement;
velocity = NaN(nNodes, nComponents);
velocityStd = velocity;
leakage = NaN(nNodes, nEpochs, 2);
lastUpdate = tic;
for node = 1:nNodes
    if isfield(options, 'stopCheck')
        options.stopCheck();
    end
    [d, s, v, sv, north] = combineNode(models, prepared, node, columns, slope);
    displacement(node, :, :) = reshape(d, 1, nEpochs, nComponents);
    sigma(node, :, :) = reshape(s, 1, nEpochs, nComponents);
    velocity(node, :) = v;
    velocityStd(node, :) = sv;
    if nComponents == 2
        leakage(node, :, :) = reshape(north, 1, nEpochs, 2);
    end
    if isfield(options, 'progressCallback') && (node == 1 || toc(lastUpdate) >= 1 || node == nNodes)
        options.progressCallback(100 * node / nNodes, sprintf( ...
            'Combining geometries and covariance: %d / %d nodes', node, nNodes));
        lastUpdate = tic;
    end
end

northLeakage = [];
northLeakageByEpoch = [];
if nComponents == 2
    northLeakage = reshape(leakage(:, end, :), nNodes, 2);
    northLeakageByEpoch = leakage;
end
for name = {'progressCallback', 'stopCheck'}
    if isfield(options, name{1})
        options = rmfield(options, name{1});
    end
end
result = struct('mode', report.mode, 'components', {components}, ...
    'pointId', first.pointId(:), 'lonlat', first.lonlat, 'xy', first.xy, ...
    'dates', dates, 'displacement', displacement, 'std', sigma, ...
    'velocity', velocity, 'velocityStd', velocityStd, ...
    'northLeakage', northLeakage, 'northLeakageByEpoch', northLeakageByEpoch, ...
    'amplification', report.amplification, 'sources', sourceRecords(models, report), ...
    'report', report, 'options', options, ...
    'uncertainty', ['Full conditional prediction covariance through spatial/time ' ...
        'interpolation, temporal referencing and weighted LOS inversion, including ' ...
        'velocity. Independent tracks. Excludes hyperparameter/model-selection and ' ...
        'geometry uncertainty, as in the source estimators.'], ...
    'grid', struct('projDim', first.projDim, 'epsgCode', first.epsgCode, ...
        'gridResolution', first.gridResolution, 'gridSize', first.gridSize, ...
        'gridOrigin', first.gridOrigin));
end

function prepared = prepareModels(models, first, dates, nodesMatch)
%PREPAREMODELS Build the actual interpolation/reference operators once.
prepared = cell(size(models));
nNodes = size(first.xy, 1);
nEpochs = numel(dates);
for k = 1:numel(models)
    m = models{k};
    nSource = size(m.xy, 1);
    if nodesMatch(k)
        spatial = speye(nSource);
        inside = true(nSource, 1);
        incidence = m.incidenceDeg;
    else
        triangulation = delaunayTriangulation(m.xy);
        [triangle, barycentric] = pointLocation(triangulation, first.xy);
        inside = isfinite(triangle);
        vertices = triangulation.ConnectivityList(triangle(inside), :);
        spatial = sparse(repmat(find(inside), 3, 1), vertices(:), ...
            reshape(barycentric(inside, :), [], 1), nNodes, nSource);
        incidence = phase_project.pointGeometry(m.lonlat(:, 1), m.lonlat(:, 2), ...
            m.incidenceDeg, first.lonlat(:, 1), first.lonlat(:, 2));
    end
    temporal = sparse(interp1(datenum(m.dates(:)), eye(numel(m.dates)), ...
        datenum(dates(:)), 'linear')); %#ok<DATNM> % Common numeric time axis.
    temporal = temporal - repmat(temporal(1, :), nEpochs, 1);
    prepared{k} = struct('spatial', spatial, 'temporal', temporal, ...
        'inside', inside, 'los', phase_project.losVector(incidence, m.headingDeg, m.lookSide), ...
        'displacement', spatial * double(m.displacement) * temporal');
end
end

function [d, s, velocity, velocityStd, leakage] = combineNode(models, prepared, node, columns, slope)
%COMBINENODE Resolve one node, retaining its full temporal covariance.
nEpochs = numel(slope);
nComponents = numel(columns);
d = NaN(nEpochs, nComponents);
s = d;
velocity = NaN(1, nComponents);
velocityStd = velocity;
leakage = NaN(nEpochs, 2);
covariances = cell(numel(models), 1);
values = zeros(numel(models), nEpochs);
los = zeros(numel(models), 3);
available = false(numel(models), 1);
for k = 1:numel(models)
    p = prepared{k};
    if ~p.inside(node) || any(~isfinite(p.los(node, :)))
        continue
    end
    W = kron(p.temporal, p.spatial(node, :));
    covariances{k} = phase_uncertainty.propagate(models{k}.covariance, W);
    values(k, :) = p.displacement(node, :);
    los(k, :) = p.los(node, :);
    available(k) = all(isfinite(values(k, :)));
end
indices = find(available);
A = los(indices, columns);
if numel(indices) < nComponents || rank(A) < nComponents
    return
end
maps = zeros(nComponents, numel(indices), nEpochs);
for epoch = 2:nEpochs
    variance = cellfun(@(C) C(epoch, epoch), covariances(indices));
    B = phase_combine.solve(A, variance(:));
    if any(~isfinite(B), 'all')
        d(:) = NaN;
        s(:) = NaN;
        return
    end
    estimate = B * values(indices, epoch);
    exact = variance == 0;
    if any(abs(A(exact, :) * estimate - values(indices(exact), epoch)) > 1e-7)
        error('PHASE_Combine:exactConflict', ...
            'Zero-variance LOS models impose inconsistent displacement constraints.');
    end
    maps(:, :, epoch) = B;
    d(epoch, :) = estimate';
    s(epoch, :) = sqrt(max(0, (B.^2) * variance(:)))';
    if nComponents == 2
        leakage(epoch, :) = (B * los(indices, 2))';
    end
end
% This is an exact identity, not an observation with a small assigned error.
d(1, :) = 0;
s(1, :) = 0;
velocity = slope * d;
for component = 1:nComponents
    variance = 0;
    for k = 1:numel(indices)
        weights = slope .* reshape(maps(component, k, :), 1, nEpochs);
        variance = variance + weights * covariances{indices(k)} * weights';
    end
    velocityStd(component) = sqrt(max(0, variance));
end
end

function sources = sourceRecords(models, report)
%SOURCERECORDS Preserve geometry confirmation and the resampling decision.
records = cell(1, numel(models));
for k = 1:numel(models)
    m = models{k};
    evidence = 'Source model metadata';
    if isfield(m, 'lookSideSource')
        evidence = m.lookSideSource;
    end
    records{k} = struct('label', m.label, 'folder', m.folder, 'orbit', m.orbit, ...
        'headingDeg', m.headingDeg, 'incidenceMeanDeg', mean(m.incidenceDeg, 'omitnan'), ...
        'sourceExport', m.sourceExport, 'nodesInterpolated', ~report.nodesMatch(k), ...
        'lookSide', m.lookSide, 'lookSideVerified', m.lookSideVerified, ...
        'lookSideSource', evidence, 'referenceArea', phase_combine.referenceArea(m));
end
sources = [records{:}];
end
