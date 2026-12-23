function covariance = propagate(state, weights)
%PROPAGATE Covariance of linear combinations of model predictions.
%   C = phase_uncertainty.propagate(STATE, WEIGHTS) returns W*C_source*W'.
%   Columns of W follow space-fastest ordering of model.displacement(:).
%   STATE stores the factors of the estimator that produced that model.
%
%   Cross-epoch AND cross-node terms are retained. Only samples touched by
%   W are evaluated; no dense covariance over the whole grid is allocated.
%   Results are conditional on model settings and the retained observations.

if size(weights, 2) ~= state.sampleCount
    error('PHASE:CovarianceShape', ...
        'Covariance factors do not match model samples. Rerun the model.');
end
weights = sparse(weights);
if isfield(state, 'referenceRows')
    % Native STC factors describe unreferenced targets. Apply the original
    % per-node first-epoch subtraction to the requested operator as well.
    [rows, columns, values] = find(weights);
    weights = sparse([rows; rows], [columns; state.referenceRows(columns)], ...
        [values; -values], size(weights, 1), size(weights, 2));
end
support = find(any(weights, 1));
if isempty(support)
    covariance = zeros(size(weights, 1));
    return
end
W = full(weights(:, support));
switch state.kind
    case 'linear'
        design = W * state.design(support, :);
        covariance = design * state.parameterCovariance * design';
    case {'nativeSTC', 'customSTC'}
        covariance = collocationCovariance(state, support, W);
    case 'dense'
        % This representation also permits explicitly supplied covariance
        % matrices from independently validated external models.
        covariance = W * state.covariance(support, support) * W';
    otherwise
        error('PHASE:CovarianceKind', ...
            'Unsupported prediction covariance: %s.', state.kind);
end
covariance = full((covariance + covariance') / 2);
scale = max(1, max(abs(diag(covariance))));
if any(~isfinite(covariance), 'all') || any(diag(covariance) < -1e-8 * scale)
    error('PHASE:CovarianceInvalid', 'Invalid propagated prediction covariance.');
end
% Remove only negative diagonal round-off, never negative correlations.
diagonal = 1:size(covariance, 1) + 1:numel(covariance);
covariance(diagonal) = max(covariance(diagonal), 0);
end

function covariance = collocationCovariance(state, support, W)
%COLLOCATIONCOVARIANCE Joint signal/background prediction error.
%   Y = L\K_oq and F = A_q - Y'*Z give
%       C_error = K_qq - Y'*Y + F*P_background*F'.
%   The background covariance belongs to the actual preceding estimator.
q = state.coordinates(support, :);
if strcmp(state.kind, 'nativeSTC')
    if ~isfield(state,'whitenedTargets') && ~isfield(state,'separable')
        cross = signalCovariance(state, q, state.observations);
    end
    prior = signalCovariance(state, q, q);
else
    reference = q;
    reference(:, 4) = state.referenceDay;
    cross = signalCovariance(state, q, state.observations) ...
        - signalCovariance(state, reference, state.observations);
    prior = signalCovariance(state, q, q) ...
        - signalCovariance(state, reference, q) ...
        - signalCovariance(state, q, reference) ...
        + signalCovariance(state, reference, reference);
end
if isfield(state,'whitenedTargets')
    Y = state.whitenedTargets(:,support) * W';
elseif isfield(state,'separable')
    Y = phase_model_science.separableTargets(state.separable, q, W);
else
    Y = state.factor \ (W * cross)';
end
F = W * state.design(support, :) - Y' * state.whitenedDesign;
covariance = W * prior * W' - Y' * Y + F * state.parameterCovariance * F';
if isfield(state, 'assignedCovariance') && any(state.assignedCovariance(:))
    % Assigned custom-parameter errors affect both deterministic prediction
    % and the residual fit. This factor includes their cross contribution.
    sensitivity = W * state.assignedDesign(support, :) - Y' * state.whitenedAssigned;
    covariance = covariance + sensitivity * state.assignedCovariance * sensitivity';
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
