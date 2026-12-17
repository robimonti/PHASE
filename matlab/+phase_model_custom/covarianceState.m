function state = covarianceState(q, referenceDay, observations, fit, residual)
%COVARIANCESTATE Export the same joint error model used by predict().
%   STATE retains deterministic/residual cross terms, assigned errors of
%   fixed parameters and the optional automatic residual field. It needs no
%   user-defined .m file when Combine geometries later reads the factors.
%
%   Q and OBSERVATIONS use [x y chainage time]. Output samples must already
%   be in space-fastest order. All target derivatives are relative to the
%   same REFERENCEDAY as the predictions.

reference = q;
reference(:, 4) = referenceDay;
[~, J] = phase_model_custom.evaluate(fit.definition, fit.values, q, fit.context);
[~, J0] = phase_model_custom.evaluate(fit.definition, fit.values, reference, fit.context);
assignedTarget = J - J0;
design = assignedTarget(:, fit.free);
if isfield(fit, 'temporalTrend') && fit.temporalTrend.degree > 0
    trend = fit.temporalTrend;
    if isfield(trend, 'kind')
        trendDesign = phase_model_science.spaceTimeBasis(q, trend, referenceDay);
    else
        trendDesign = phase_model_science.trendBasis(q(:, 4), referenceDay, ...
            trend.scale, trend.degree);
    end
    restore = ~isfield(trend, 'restore') || trend.restore;
    design = [design, double(restore) * trendDesign];
end
assignedCovariance = fit.definition.assignedCovariance;
if strcmp(residual.kind, 'STC')
    % The whitened signal predictor and actual background fit have the
    % same error expression as the native collocation engine.
    state = struct('schema', 1, 'kind', 'customSTC', 'sampleCount', size(q, 1), ...
        'coordinates', q, 'referenceDay', referenceDay, 'observations', observations, ...
        'settings', residual.settings, 'factor', residual.factor, ...
        'design', design, 'whitenedDesign', residual.factor \ fit.J, ...
        'parameterCovariance', fit.L * residual.C * fit.L');
    if any(assignedCovariance(:))
        state.assignedCovariance = assignedCovariance;
        state.assignedDesign = assignedTarget + design * fit.assignedSensitivity;
        [~, observationJacobian] = phase_model_custom.evaluate( ...
            fit.definition, fit.values, observations, fit.context);
        state.whitenedAssigned = residual.factor \ ...
            (observationJacobian + fit.J * fit.assignedSensitivity);
    end
else
    % A common coefficient map preserves all correlations between the
    % deterministic fit and the spline fitted to its residuals:
    %   H = [J_target, B_target] * [L; M*(I - J_obs*L)].
    splineDesign = residual.basis(q, residual.nativeState) ...
        - residual.basis(reference, residual.nativeState);
    splineMap = residual.coefficientMap;
    coefficientMap = [fit.L; splineMap - (splineMap * fit.J) * fit.L];
    jointDesign = [sparse(design), splineDesign];
    covariance = residual.noiseVariance * (coefficientMap * coefficientMap');
    if any(assignedCovariance(:))
        [~, observationJacobian] = phase_model_custom.evaluate( ...
            fit.definition, fit.values, observations, fit.context);
        assignedMap = [fit.assignedSensitivity; ...
            -splineMap * (observationJacobian + fit.J * fit.assignedSensitivity); ...
            eye(size(assignedCovariance))];
        jointDesign = [jointDesign, sparse(assignedTarget)];
        covariance = blkdiag(covariance, zeros(size(assignedCovariance))) ...
            + assignedMap * assignedCovariance * assignedMap';
    end
    state = phase_uncertainty.linear(jointDesign, covariance);
end
state.definition = ['Local joint prediction/sampling covariance, conditional on ' ...
    'covariance/spline settings, selected mean field and outlier mask. Different ' ...
    'tracks are assumed independent.'];
end
