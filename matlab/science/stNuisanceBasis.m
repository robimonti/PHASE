function A = stNuisanceBasis(t, coords, epochs, inclined)
%STNUISANCEBASIS Nuisance background of the spatio-temporal engines.
%
%   A = stNuisanceBasis(t, coords, epochs, inclined)
%
% Columns: static orbital ramp (one column per centered coordinate), then the
% epoch-wise atmospheric terms: one bias per epoch (small AOI), or a bias and
% one slope per coordinate per epoch (large AOI, inclined = true), ordered
% epoch by epoch as [bias, slope_1, ..., slope_d].
%
% t      - acquisition time of each sample [n x 1], one of the epochs
% coords - centered spatial coordinates [n x d] (d = 1: s; d = 2: x, y)
% epochs - acquisition epochs [m x 1]
%
% The orbital ramp and part of the atmospheric terms are not separable from
% the signal polynomial; estimateBackgroundSigNui removes those directions.

t = t(:);
n = numel(t);
[found, ep] = ismember(t, epochs(:));
if ~all(found)
    error('PHASE:nuisanceEpoch', 'Some samples do not fall on an acquisition epoch.');
end
m = numel(epochs);
d = size(coords, 2);
if ~inclined
    A_atm = sparse((1:n)', ep, 1, n, m);
else
    k = 1 + d;
    I = repmat((1:n)', k, 1);
    J = (ep - 1) * k + (1:k);
    V = [ones(n, 1), coords];
    A_atm = sparse(I, J(:), V(:), n, k * m);
end
A = [sparse(coords), A_atm];
if numel(A) <= 5e7
    A = full(A);
end
end
