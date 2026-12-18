function reason = eligibility(model)
%ELIGIBILITY Requirements a single model must meet before it can be selected.
reason = '';
if ~ismember(model.procType,{'spatialDET','spatialSTC'})
    reason = sprintf('Combine geometries needs a space-time model (spatial DET or STC): %s uses %s.', ...
        model.label,model.procType);
elseif ~isfield(model,'covariance') || ~isfield(model.covariance,'sampleCount') || ...
        (isfield(model,'displacement') && model.covariance.sampleCount ~= numel(model.displacement)) || ...
        model.covariance.sampleCount ~= size(model.xy,1)*numel(model.dates)
    reason = sprintf('%s has no complete prediction covariance. Rerun Displacement Modeling with PHASE 7.6.0 or later.',model.label);
elseif ~strcmp(model.quantity,'line-of-sight displacement')
    reason = 'Only line-of-sight models can be combined.';
elseif isempty(model.orbit) || all(~isfinite(model.incidenceDeg)) || ~isfinite(model.headingDeg)
    reason = 'Line-of-sight geometry is unavailable.';
end
end
