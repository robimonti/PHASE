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
%     minOverlapDays (60)       - minimum period without a velocity warning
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
    reason = phase_combine.eligibility(model);
    if ~isempty(reason), report = add(report,'error',reason); end
    if ~isfield(model, 'lookSideVerified') || ~model.lookSideVerified
        report = add(report, 'error', sprintf( ...
            '%s: the antenna look side is not verified. In Combine geometries, choose Right-looking or Left-looking in this model''s Look side menu.', model.label));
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

% Verify the grid before constructing the interpolants.
report.nodesMatch(1) = true;
for k = 2:numel(models)
    m = models{k};
    [reason,same] = phase_combine.gridCompatibility(first,m,options.nodeTolerance);
    report.nodesMatch(k) = same;
    if ~isempty(reason)
        report = add(report,'error',reason);
        continue
    end
    if isfield(first,'aoi') && isfield(m,'aoi') && ~isequaln(first.aoi,m.aoi) && ...
            area(xor(polyshape(first.aoi),polyshape(m.aoi))) > 0
        report = add(report,'warning',sprintf('AOI differ: combined on the nodes of %s.',first.label));
    end
    if ~same
        report = add(report,'warning',sprintf(['Grid nodes differ. %s will be interpolated onto ' ...
            'the nodes of %s wherever both models have coverage.'],m.label,first.label));
    elseif ~isequaln(first.gridOrigin,m.gridOrigin) || ~isequaln(first.gridResolution,m.gridResolution)
        report = add(report,'info',sprintf('Grid metadata differ. Model nodes match within %.3g m.',options.nodeTolerance));
    end
end

% Common period.
starts = cellfun(@(m) m.dates(1),models,'UniformOutput',false);
ends = cellfun(@(m) m.dates(end),models,'UniformOutput',false);
report.commonStart = max([starts{:}]);
report.commonEnd = min([ends{:}]);
overlap = days(report.commonEnd - report.commonStart);
if report.commonStart + days(options.stepDays) > report.commonEnd
    report = add(report,'error',sprintf(['Common period %.1f days with a %.1f-day epoch spacing. ' ...
        'Choose a spacing that gives at least two common epochs.'],max(overlap,0),options.stepDays));
else
    report = add(report,'info',sprintf('Common period: %s to %s (%g days).', ...
        char(report.commonStart,'yyyy-MM-dd'),char(report.commonEnd,'yyyy-MM-dd'),overlap));
    if overlap < options.minOverlapDays
        report = add(report,'warning',sprintf(['Short common period (%g days): velocities are ' ...
            'poorly constrained and sensitive to short-term noise.'],overlap));
    elseif floor(overlap/options.stepDays)+1 < 6
        report = add(report,'warning','Fewer than six common epochs: interpret the fitted velocities with care.');
    end
end

% Report each reference alongside the decision so users can correct it.
refs = cellfun(@(m) [double(m.referenceLonLat(:))' double(m.referenceRadius)],models,'UniformOutput',false);
refs = vertcat(refs{:});
if any(~isfinite(refs(:))) || any(abs(refs(:,1:2)-refs(1,1:2))>1e-5,'all') || ...
        any(abs(refs(:,3)-refs(1,3))>1)
    report.referenceDiffers = true;
    labels = cellfun(@referenceLabel,models,'UniformOutput',false);
    text = [strjoin(labels,' · ') '. Each track measures motion relative to its own reference area. ' ...
        'Differences in reference motion carry through to the combined components. In StaMPS PSI › ' ...
        'Reference area, set the same circle for both tracks, export again and rerun the models.'];
    if options.allowDifferentReference
        report = add(report,'warning',text);
    else
        report = add(report,'error',text);
    end
end
report = add(report,'info',phase_combine.formalUncertainty());

% Geometry: well-conditioned east/up, and whether north can be resolved.
A = zeros(numel(models),3);
for k = 1:numel(models)
    m = models{k};
    if isempty(m.orbit) || all(~isfinite(m.incidenceDeg)) || ~isfinite(m.headingDeg), return; end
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

function text = referenceLabel(model)
%REFERENCELABEL Display verified provenance, with a fallback for older outputs.
area = phase_combine.referenceArea(model);
switch area.type
    case 'circle'
        lon = area.centerLonLat(1);
        lat = area.centerLonLat(2);
        ns = 'N'; if lat<0, ns = 'S'; end
        ew = 'E'; if lon<0, ew = 'W'; end
        description = sprintf('circle %.5f° %s %.5f° %s, r = %g m',abs(lat),ns,abs(lon),ew,area.radiusM);
    case 'whole'
        description = 'whole processed area';
    case 'polygon'
        description = 'polygon';
    otherwise
        description = 'reference area unknown';
end
text = sprintf('%s: %s',model.label,description);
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
