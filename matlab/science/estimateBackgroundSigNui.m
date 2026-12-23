function bg = estimateBackgroundSigNui(y, Q, A_sig, A_nui, mask_sig, protectFn, alpha_sig, captureInfluence)
%ESTIMATEBACKGROUNDSIGNUI Background of the spatio-temporal engines.
%
% The signal background eta_sig (polynomial in space and time, retained in
% the reconstructed displacement) is always estimated first. The nuisance
% background eta_nui (orbital ramp and epoch-wise atmospheric terms, removed)
% is then estimated, if requested, with its basis restricted to what eta_sig
% cannot describe:
%
%   A_nui_tilde = A_nui - A_sig * K,   K = (A_sig' W A_sig)^-1 A_sig' W A_nui,
%
% so that A_sig' W A_nui_tilde = 0. A spatially uniform temporal evolution and
% the linear spatial terms are thereby attributed to deformation. The joint
% adjustment with [A_sig, A_nui_tilde] has full rank once the directions that
% vanish in the projection are dropped (QR with column pivoting), and returns
% exactly this two-step solution, so both parts can be propagated together.
% Non-significant parameters are removed by backward elimination (t-test).
%
% Inputs:
%   y         - observations [n x 1]
%   Q         - observation covariance (sparse diagonal or dense) [n x n]
%   A_sig     - signal-background design matrix [n x p_sig]
%   A_nui     - nuisance design matrix [n x p_nui], or [] if not requested
%   mask_sig  - initial active columns of A_sig [p_sig x 1] (logical)
%   protectFn - handle @(t_stats, mask) applied to the signal t-statistics
%               (protected temporal terms), or [] for none
%   alpha_sig - significance level of the backward elimination
%
% Output structure bg:
%   x_sig, mask_sig   - signal coefficients (zeros where eliminated) and mask
%   x_nui, mask_nui   - nuisance coefficients on the restricted basis
%                       (zeros where dropped/eliminated) and mask
%   K                 - [p_sig x p_nui] projection coefficients (rows of
%                       inactive signal terms are zero). The nuisance at any
%                       point with basis rows a_sig, a_nui is
%                       a_nui * x_nui - a_sig * (K * x_nui).
%   fit_sig, fit_nui  - fitted values at the observations
%   sigma0_sq         - a posteriori variance factor of the joint adjustment
%   influence        - optional map from y to retained signal/nuisance
%                      coefficients (CAPTUREINFLUENCE true); reuses the actual
%                      whitening and normal matrices, including stabilization.

if nargin < 6, protectFn = []; end
if nargin < 7 || isempty(alpha_sig), alpha_sig = 0.05; end
if nargin < 8 || isempty(captureInfluence), captureInfluence = false; end
y = y(:);
n = numel(y);
p_sig = size(A_sig, 2);
mask_sig = logical(mask_sig(:));

% Whitening once per call: W = Q^-1 = R^-1 R^-T
[whiten, isDiag, unwhitenRows] = local_whitener(Q);
y_w = whiten(y);
Asig_w = whiten(full(A_sig));

% 1) Signal background: backward elimination on A_sig alone
[mask_sig, x_act, sigma0_sq, signalMap] = local_backward(Asig_w, y_w, mask_sig, protectFn, alpha_sig, 0, 'signal', captureInfluence, n);
bg.x_sig = zeros(p_sig, 1);
bg.x_sig(mask_sig) = x_act;
bg.mask_sig = mask_sig;
bg.fit_sig = A_sig * bg.x_sig;
bg.sigma0_sq = sigma0_sq;

% 2) Nuisance background on the restricted basis
if isempty(A_nui)
    bg.x_nui = zeros(0, 1); bg.mask_nui = false(0, 1);
    bg.K = zeros(p_sig, 0); bg.fit_nui = zeros(n, 1);
    if captureInfluence, bg.influence = unwhitenRows(signalMap); end
    return
end
p_nui = size(A_nui, 2);
Anui_w = whiten(full(A_nui));
Zs = Asig_w(:, mask_sig);
K_act = zeros(nnz(mask_sig), p_nui);
if any(mask_sig)
    K_act = (Zs' * Zs) \ (Zs' * Anui_w);
end
Anui_t_w = Anui_w - Zs * K_act;          % whitened restricted basis

% Drop the directions that vanish in the projection (rank deficiency)
mask_nui = false(p_nui, 1);
colNorm = vecnorm(Anui_t_w);
scale = max(vecnorm(Anui_w));
candidate = colNorm > 1e-10 * max(scale, eps);
if any(candidate)
    idx = find(candidate);
    Ascaled = Anui_t_w(:, idx) ./ colNorm(idx);
    [~, R, E] = qr(Ascaled, 0);
    d = abs(diag(R));
    r = sum(d > 1e-9 * max(d(1), eps));
    mask_nui(idx(E(1:r))) = true;
end
dropped = p_nui - nnz(mask_nui);
if dropped > 0
    fprintf('    > Nuisance basis: %d of %d terms already described by the signal background (not separable), dropped.\n', ...
        dropped, p_nui);
end

% Residual of the signal stage, then elimination on the restricted basis.
% Columns are W-orthogonal to the signal ones, so the joint adjustment
% returns the same signal coefficients and these nuisance coefficients.
r_w = y_w - Zs * x_act;
[mask_nui, x_nui_act, sigma0_sq, nuisanceMap] = local_backward(Anui_t_w, r_w, mask_nui, [], alpha_sig, nnz(mask_sig), 'nuisance', captureInfluence, n);

bg.x_nui = zeros(p_nui, 1);
bg.x_nui(mask_nui) = x_nui_act;
bg.mask_nui = mask_nui;
bg.K = zeros(p_sig, p_nui);
bg.K(mask_sig, :) = K_act;
bg.fit_nui = A_nui * bg.x_nui - A_sig * (bg.K * bg.x_nui);
bg.sigma0_sq = sigma0_sq;
bg.whitenedDiagonal = isDiag;
if captureInfluence
    nuisanceMap = nuisanceMap - (nuisanceMap * Zs) * signalMap;
    bg.influence = unwhitenRows([signalMap; nuisanceMap]);
end
end


function [whiten, isDiag, unwhitenRows] = local_whitener(Q)
%LOCAL_WHITENER Returns f(M) = R' \ M with Q = R' R (W = Q^-1), handling diagonal Q cheaply.
if isstruct(Q) % exact separable covariance; whitened vectors have nt*np rows
    isDiag = false;
    whiten = @(M) phase_model_science.separableApply(Q,'whiten',M);
    unwhitenRows = @(M) phase_model_science.separableApply(Q,'rows',M);
    return
end
isDiag = issparse(Q) && nnz(Q) == size(Q, 1) && nnz(diag(Q)) == size(Q, 1);
if ~isDiag && ~issparse(Q)
    isDiag = isequal(Q, diag(diag(Q)));
end
if isDiag
    s = sqrt(full(diag(Q)));
    whiten = @(M) M ./ s;
    unwhitenRows = @(M) M ./ s';
else
    Qf = full(Q);
    [R, p] = chol(Qf);
    if p > 0
        jitter = 1e-10 * max(diag(Qf));
        while p > 0
            Qf(1:size(Qf,1)+1:end) = Qf(1:size(Qf,1)+1:end) + jitter;
            [R, p] = chol(Qf);
            jitter = jitter * 10;
        end
    end
    whiten = @(M) R' \ M;
    unwhitenRows = @(M) M / R';
end
end


function [mask, x_act, sigma0_sq, influence] = local_backward(A_w, y_w, mask, protectFn, alpha_sig, n_fixed, label, captureInfluence, n)
%LOCAL_BACKWARD Backward elimination on whitened design/observations (ordinary LS).
x_act = zeros(0, 1);
influence = zeros(0, numel(y_w));
sigma0_sq = (y_w' * y_w) / max(n - n_fixed, 1);
elim_iter = 0;
fprintf('    > Starting Backward Elimination (%s background)...\n', label);
while any(mask)
    elim_iter = elim_iter + 1;
    A_curr = A_w(:, mask);
    N = A_curr' * A_curr;
    rhs = A_curr' * y_w;
    usePinv = cond(N) > 1e12;
    if usePinv
        N_inv = pinv(N);
        x_act = N_inv * rhs;
    else
        N_inv = inv(N);
        x_act = N \ rhs;
    end
    v = y_w - A_curr * x_act;
    dof = n - n_fixed - nnz(mask);
    sigma0_sq = (v' * v) / max(dof, 1);
    t_stats = x_act ./ sqrt(sigma0_sq * diag(N_inv));
    if ~isempty(protectFn)
        t_stats = protectFn(t_stats, mask);
    end
    try
        t_crit = tinv(1 - alpha_sig/2, max(dof, 1));
    catch
        t_crit = 1.96;
    end
    [min_t, min_local] = min(abs(t_stats));
    active = find(mask);
    if min_t < t_crit
        fprintf('      [Elim %d] Removing %s term %d. t=%.3f < %.3f\n', ...
            elim_iter, label, active(min_local), min_t, t_crit);
        mask(active(min_local)) = false;
    else
        if captureInfluence
            if usePinv, influence = N_inv * A_curr';
            else, influence = N \ A_curr'; end
        end
        return
    end
end
x_act = zeros(0, 1);
end
