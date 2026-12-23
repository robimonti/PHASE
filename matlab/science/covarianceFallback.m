function coeffs = covarianceFallback(lags, covariance, cofactor, kernel, power)
%COVARIANCEFALLBACK Kernel fit with few bins; lag 0 is excluded (nugget).
use = lags > 0 & isfinite(covariance); x = lags(use); y = covariance(use); w = 1./cofactor(use);
total = max(covariance(1), eps); coeffs = [1e-3*total; (max(lags)/2)^-power];
if isempty(x), return; end
best = inf;
for L = logspace(log10(min(x)/3), log10(2*max(x)), 60)
    g = kernel([1; L^-power], x); c = min(max(sum(w.*g.*y)/sum(w.*g.^2), 1e-3*total), total);
    cost = sum(w.*(y-c*g).^2);
    if cost < best, best = cost; coeffs = [c; L^-power]; end
end
end
