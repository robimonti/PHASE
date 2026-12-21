function covariance = propagate(state, weights)
%PROPAGATE Covariance of linear combinations of model predictions.
%   C = phase_uncertainty.propagate(STATE, WEIGHTS) returns W*C_source*W'.
%   Columns of W follow space-fastest ordering of model.displacement(:).
%   STATE stores the factors of the estimator that produced that model.
%
%   Cross-epoch AND cross-node terms are retained. Only samples touched by
%   W are evaluated; no dense covariance over the whole grid is allocated.
%   Results are conditional on model settings and the retained observations.

% A cell array requests one independent Gram product per operator. Dense
% solves share a right-hand-side batch, but no cross-operator terms are built.
multiple = iscell(weights);
if ~multiple, weights = {weights}; end
if isfield(state,'covarianceDiagonal') && ~isfield(state,'factor') && ...
        ~isfield(state,'whitenedTargets')
    [state.factor,~,factorCleanup] = phase_uncertainty.factorNative(state); %#ok<NASGU>
end
selections = cellfun(@(w) selectSupport(state,w),weights,'UniformOutput',false);
covariance = cell(size(weights));
switch state.kind
    case 'linear'
        for k = 1:numel(weights)
            selected = selections{k};
            design = selected.W * state.design(selected.support,:);
            covariance{k} = design * state.parameterCovariance * design';
        end
    case {'nativeSTC', 'customSTC'}
        covariance = collocationCovariances(state,selections);
    case 'dense'
        for k = 1:numel(weights)
            selected = selections{k};
            covariance{k} = selected.W * state.covariance(selected.support,selected.support) * selected.W';
        end
    otherwise
        error('PHASE:CovarianceKind','Unsupported prediction covariance: %s.',state.kind);
end
covariance = cellfun(@validateCovariance,covariance,'UniformOutput',false);
if ~multiple, covariance = covariance{1}; end
end

function selected = selectSupport(state,weights)
if size(weights,2) ~= state.sampleCount
    error('PHASE:CovarianceShape', ...
        'Covariance factors do not match model samples. Rerun the model.');
end
weights = sparse(weights);
if isfield(state,'referenceRows')
    % Apply the model's first-epoch subtraction to the requested operator.
    [rows,columns,values] = find(weights);
    weights = sparse([rows; rows],[columns; state.referenceRows(columns)], ...
        [values; -values],size(weights,1),size(weights,2));
end
support = find(any(weights,1));
selected = struct('support',support,'W',full(weights(:,support)));
end

function covariance = validateCovariance(covariance)
covariance = full((covariance + covariance') / 2);
scale = max([1; abs(diag(covariance))]);
if any(~isfinite(covariance),'all') || any(diag(covariance) < -1e-8 * scale)
    error('PHASE:CovarianceInvalid','Invalid propagated prediction covariance.');
end
% Remove only negative diagonal round-off, never negative correlations.
diagonal = 1:size(covariance,1)+1:numel(covariance);
covariance(diagonal) = max(covariance(diagonal),0);
end

function covariances = collocationCovariances(state,selections)
% Joint signal/background error K_qq - Y'*Y + F*P_background*F', with
% Y = L\K_oq and F = A_q - Y'*Z. Retain the estimator actually used.
native = strcmp(state.kind,'nativeSTC');
cached = isfield(state,'whitenedTargets');
counts = cellfun(@(s) size(s.W,1),selections);
ends = cumsum(counts);
starts = ends-counts+1;
covariances = cell(size(selections));

if ~cached
    rhs = zeros(size(state.observations,1),sum(counts));
    for k = 1:numel(selections)
        selected = selections{k};
        q = state.coordinates(selected.support,:);
        if isfield(state,'crossKernel')
            lookup = state.crossKernel;
            cross = (lookup.time(lookup.targetTime(selected.support),lookup.obsTime) .* ...
                lookup.space(lookup.targetSpace(selected.support),lookup.obsSpace)) / state.timeParameters(1);
        else
            cross = signalCovariance(state,q,state.observations);
        end
        if native
            rhs(:,starts(k):ends(k)) = (sparse(selected.W) * cross)';
        else
            reference = q;
            reference(:,4) = state.referenceDay;
            cross = cross - signalCovariance(state,reference,state.observations);
            rhs(:,starts(k):ends(k)) = (selected.W * cross)';
        end
    end
    clear cross
    whitened = phase_uncertainty.solveFactor(state.factor,rhs);
    clear rhs
end
for k = 1:numel(selections)
    selected = selections{k};
    support = selected.support;
    W = selected.W;
    q = state.coordinates(support,:);
    prior = signalCovariance(state,q,q);
    if ~native
        reference = q;
        reference(:,4) = state.referenceDay;
        prior = prior - signalCovariance(state,reference,q) ...
            - signalCovariance(state,q,reference) + signalCovariance(state,reference,reference);
    end
    if cached
        Y = state.whitenedTargets(:,support) * W';
    else
        Y = whitened(:,starts(k):ends(k));
    end
    F = W * state.design(support,:) - Y' * state.whitenedDesign;
    covariance = W * prior * W' - Y' * Y + F * state.parameterCovariance * F';
    if isfield(state,'assignedCovariance') && any(state.assignedCovariance(:))
        sensitivity = W * state.assignedDesign(support,:) - Y' * state.whitenedAssigned;
        covariance = covariance + sensitivity * state.assignedCovariance * sensitivity';
    end
    covariances{k} = covariance;
end
end

function covariance = signalCovariance(state, a, b)
%SIGNALCOVARIANCE Reuse the fitted native kernels without refitting them.
if strcmp(state.kind, 'customSTC')
    covariance = phase_model_custom.kernel(a, b, state.settings);
else
    timeLag = abs(a(:, 1) - b(:, 1)');
    if size(a, 2) == 2
        spaceLag = abs(a(:, 2) - b(:, 2)');
    else
        spaceLag = hypot(a(:, 2) - b(:, 2)', a(:, 3) - b(:, 3)');
    end
    covariance = state.timeFunction(state.timeParameters, timeLag) .* ...
        state.spaceFunction(state.spaceParameters, spaceLag) / state.timeParameters(1);
end
end
