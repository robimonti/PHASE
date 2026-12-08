function B=trendBasis(times,reference,scale,degree)
%TRENDBASIS Polynomial time basis that is zero at a reference epoch.
%   B = phase_model_science.trendBasis(TIMES, REFERENCE, SCALE, DEGREE)
%   returns B(:,k) = (t/SCALE)^k - (REFERENCE/SCALE)^k for k = 1..DEGREE.
%   SCALE (days) keeps the columns well conditioned. Because every column
%   vanishes at REFERENCE, the trend shares the observations' reference
%   epoch and describes relative displacements.
u=double(times(:))/scale;u0=reference/scale;
B=u.^(1:degree)-u0.^(1:degree);
end
