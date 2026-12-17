function influence = solve(design, variance)
%SOLVE WLS influence including exact zero-variance observations.
%   B = phase_combine.solve(A, VARIANCE) maps LOS observations to ground
%   components. Positive variances use WLS. Exact rows impose constraints;
%   noisy observations resolve only the remaining null space. A NaN matrix
%   means that the available geometry cannot resolve all components.
nComponents = size(design, 2);
nModels = size(design, 1);
influence = NaN(nComponents, nModels);
if rank(design) < nComponents || any(~isfinite(design), 'all') || ...
        any(~isfinite(variance)) || any(variance < 0)
    return
end
exact = variance == 0;
if any(exact)
    constraint = design(exact, :);
    particular = pinv(constraint);
    remaining = null(constraint);
    influence = zeros(nComponents, nModels);
    influence(:, exact) = particular;
    if isempty(remaining)
        return
    end
    noisy = design(~exact, :);
    weights = 1 ./ sqrt(variance(~exact));
    reduced = (noisy * remaining) .* weights;
    if rank(reduced) < size(remaining, 2)
        influence(:) = NaN;
        return
    end
    correction = remaining * (reduced \ diag(weights));
    influence(:, ~exact) = correction;
    influence(:, exact) = particular - correction * noisy * particular;
else
    weights = 1 ./ sqrt(variance);
    weighted = design .* weights;
    if rcond(weighted' * weighted) < 1e-10
        return
    end
    influence = weighted \ diag(weights);
end
end
