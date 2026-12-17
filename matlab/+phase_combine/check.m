function report = check(models, options)
%CHECK Can these Displacement Modeling results be combined, and how?
%   REPORT = phase_combine.check(MODELS) inspects the model results read
%   by phase_combine.readModel (a struct array or cell array) and returns:
%     ok          - false when an error prevents the combination
%     messages    - struct array (level 'error'|'warning'|'info', text)
%     mode        - '2D' (east and up, north assumed zero) or '3D'
%     amplification - median noise amplification [east north up] of the
%                   3D solution for unit LOS noise (NaN with two models)
%     nodesMatch  - per model, true when its nodes are those of model 1
%     commonStart, commonEnd - overlap of the modelled periods (datetime)
%
%   REPORT = phase_combine.check(MODELS, OPTIONS) with fields (defaults):
%     maxNorthAmplification (6) - 3D only if north noise is amplified less
%     components ('auto')       - 'auto', '2D' or '3D'
%     nodeTolerance (0.05)      - metres for two nodes to be the same
%     minOverlapDays (60)       - shortest acceptable common period
%
%   See also phase_combine.combine.
if nargin < 2, options = struct(); end
options = phase_combine.defaultOptions(options);
models = toCell(models);
report = struct('ok',true,'messages',struct('level',{},'text',{}), ...
    'mode','2D','amplification',[NaN NaN NaN], ...
    'nodesMatch',false(1,numel(models)), ...
    'commonStart',NaT,'commonEnd',NaT,'referenceDiffers',false);
if numel(models) < 2
    report = add(report,'error','Choose at least two model results.');
    return
end
first = models{1};
% Covariance-free legacy results cannot silently fall back to marginal errors.
sourceKeys = cell(1, numel(models));
for k = 1:numel(models)
    model = models{k};
    if ~isfield(model, 'covariance') || ~isfield(model.covariance, 'sampleCount') || ...
            model.covariance.sampleCount ~= numel(model.displacement)
        report = add(report, 'error', sprintf( ...
            '%s has no complete prediction covariance. Rerun Displacement Modeling with PHASE 7.6.0 or later.', model.label));
    end
    if ~isfield(model, 'lookSideVerified') || ~model.lookSideVerified
        report = add(report, 'error', sprintf( ...
            '%s: the antenna look side is not verified. Select Right-looking or Left-looking for this model.', model.label));
    end
    source = char(string(model.sourceExport));
    if ~isempty(source)
        source = char(java.io.File(source).getCanonicalPath());
        if ispc
            source = lower(source);
        end
        if any(strcmp(sourceKeys(1:k-1), source))
            report = add(report, 'error', ['Two models use the same source export. ' ...
                'Different fits of the same observations are not independent acquisition datasets.']);
        end
    end
    sourceKeys{k} = source;
end

% Same kind of model and the same projection.
dims = cellfun(@(m) char(string(m.projDim)),models,'UniformOutput',false);
types = cellfun(@(m) char(string(m.procType)),models,'UniformOutput',false);
if any(strcmp(types,'temporal'))
    report = add(report,'error', ['Purely temporal models have one node per PS, which differ ' ...
        'between geometries. Use a 1D or 2D spatial model with the same AOI and grid.']);
end
if numel(unique(dims)) > 1
    report = add(report,'error','The models mix 1D and 2D results.');
end
epsg = cellfun(@(m) double(m.epsgCode),models);
if numel(unique(epsg)) > 1
    report = add(report,'error',sprintf('The models use different projections (EPSG %s).', ...
        strjoin(string(unique(epsg)),', ')));
end
quantities = cellfun(@(m) char(string(m.quantity)),models,'UniformOutput',false);
if ~all(strcmp(quantities,'line-of-sight displacement'))
    report = add(report,'error','Only line-of-sight models can be combined.');
end

% Nodes.
report.nodesMatch(1) = true;
for k = 2:numel(models)
    m = models{k};
    same = size(m.xy,1) == size(first.xy,1) && ...
        max(abs(m.xy(:) - first.xy(:))) <= options.nodeTolerance;
    report.nodesMatch(k) = same;
    if ~same
        if strcmp(dims{1},'2D') && ~any(strcmp(types,'temporal'))
            report = add(report,'warning',sprintf(['%s does not have the nodes of %s; it will be ' ...
                'interpolated onto them. Use "Use the AOI and grid of another project" to avoid this.'], ...
                m.label,first.label));
        else
            report = add(report,'error',sprintf(['%s does not have the centerline nodes of %s. ' ...
                'Model both with the same AOI and centerline resolution.'],m.label,first.label));
        end
    end
end

% Common period.
starts = cellfun(@(m) m.dates(1),models,'UniformOutput',false);
ends = cellfun(@(m) m.dates(end),models,'UniformOutput',false);
report.commonStart = max([starts{:}]);
report.commonEnd = min([ends{:}]);
overlap = days(report.commonEnd - report.commonStart);
if overlap < options.minOverlapDays
    report = add(report,'error',sprintf('The modelled periods overlap for %.0f days only.',max(overlap,0)));
else
    report = add(report,'info',sprintf('Common period: %s to %s (%.0f days).', ...
        char(report.commonStart,'yyyy-MM-dd'),char(report.commonEnd,'yyyy-MM-dd'),overlap));
end

% Reference areas: a different reference shifts the components.
refs = cellfun(@(m) [double(m.referenceLonLat(:))' double(m.referenceRadius)],models,'UniformOutput',false);
refs = vertcat(refs{:});
% Each model is relative to its own reference area, and restarting from
% zero at the first epoch does not remove the motion of one reference
% relative to the other: a common reference is required unless the user
% explicitly accepts the difference (options.allowDifferentReference).
unknown = any(~isfinite(refs(:)));
if unknown || any(abs(refs(:,1:2) - refs(1,1:2)) > 1e-5,'all') || any(abs(refs(:,3) - refs(1,3)) > 1)
    report.referenceDiffers = true;
    if unknown
        % StaMPS' default reference (the whole area) or an older export:
        % the two datasets' references cannot be shown to coincide.
        text = ['The reference area of at least one model is the whole processed area or is ' ...
            'unknown, so a common reference cannot be verified: the relative motion of the ' ...
            'reference areas would enter the east and up components. Re-reference the PSI ' ...
            'exports to the same circle (Reference area tool) and model them again'];
    else
        text = ['The models do not share the same reference area: the relative motion of the ' ...
            'reference areas would enter the east and up components. Re-reference the PSI ' ...
            'exports to the same area (Reference area tool) and model them again'];
    end
    if options.allowDifferentReference
        report = add(report,'warning',[text '. Combined anyway, as requested.']);
    else
        report = add(report,'error',[text ', or confirm that you accept the difference.']);
    end
end

% Geometry: well-conditioned east/up, and whether north can be resolved.
A = zeros(numel(models),3);
for k = 1:numel(models)
    m = models{k};
    A(k,:) = phase_project.losVector(mean(m.incidenceDeg,'omitnan'),m.headingDeg,m.lookSide);
end
conditionEU = cond(A(:,[1 3]));
if conditionEU > 10
    report = add(report,'error',sprintf(['The viewing geometries are too similar to separate east ' ...
        'and up (condition number %.0f): combine ascending with descending.'],conditionEU));
end
if numel(models) >= 3 && rank(A) == 3
    report.amplification = sqrt(diag(inv(A'*A)))';
end
wants3D = strcmp(options.components,'3D') || ...
    (strcmp(options.components,'auto') && report.amplification(2) <= options.maxNorthAmplification);
if wants3D && isfinite(report.amplification(2))
    report.mode = '3D';
    report = add(report,'info',sprintf(['East, north and up are estimated. Noise amplification ' ...
        'for unit LOS noise: east %.1f, north %.1f, up %.1f.'],report.amplification));
else
    report.mode = '2D';
    if strcmp(options.components,'3D')
        report = add(report,'warning','North cannot be estimated with these geometries; east and up are estimated instead.');
    elseif isfinite(report.amplification(2))
        report = add(report,'info',sprintf(['North would be amplified %.1f times (limit %.1f): ' ...
            'it is assumed zero and east and up are estimated. A left-looking geometry ' ...
            '(e.g. COSMO-SkyMed left, NISAR) makes north resolvable.'], ...
            report.amplification(2),options.maxNorthAmplification));
    else
        report = add(report,'info','East and up are estimated; north is assumed zero.');
    end
end
end

function report = add(report,level,text)
%ADD Append a message; an error makes the report not ok.
report.messages(end+1) = struct('level',level,'text',text);
if strcmp(level,'error'), report.ok = false; end
end

function models = toCell(models)
%TOCELL Struct array or cell array of models as a cell array.
if isstruct(models), models = num2cell(models); end
end
