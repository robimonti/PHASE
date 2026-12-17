function state = linear(design, parameterCovariance)
%LINEAR Store the covariance factors of a referenced linear estimator.
%   DESIGN has one row per output sample in space-fastest order.
%   PARAMETERCOVARIANCE is the coefficient covariance used by the source
%   estimator. Referencing is already included in the rows of DESIGN.
state = struct('schema', 1, 'kind', 'linear', 'sampleCount', size(design, 1), ...
    'design', design, 'parameterCovariance', parameterCovariance, ...
    'definition', ['Conditional covariance of the existing model estimator; ' ...
        'includes temporal referencing.']);
end
