function op = separableFactor(t,X,observed,timeFunction,timeParameters,spaceFunction,spaceParameters,noise)
%SEPARABLEFACTOR Exact solver for the native space-time covariance of STC.
%   The covariance of a complete PS-by-epoch table is Kt x Ks plus a
%   diagonal that depends only on the epoch. Two small eigenvalue problems
%   (epochs and PS) therefore invert it exactly. Rejected observations are
%   removed with a Schur complement of the size of the missing set only.
%   T [nt x 1], X [np x 1|2], OBSERVED [nt x np] logical, NOISE [nt x 1].
%   Observation vectors use OBSERVED(:) order (time fastest). Returns [] if
%   the method does not apply; the caller then keeps the dense solution.
%   Environment variable PHASE_STC_SOLVER=dense always disables it.
op = [];
t = double(t(:)); X = double(X); noise = double(noise(:));
if strcmpi(getenv('PHASE_STC_SOLVER'),'dense') || timeParameters(1) == 0 || ...
        any(~isfinite([timeParameters(:);spaceParameters(:);noise])) || any(noise <= 0)
    return
end
nt = numel(t); np = size(X,1);
missing = find(~observed(:));
m = numel(missing);
if m > 20000 || m >= nnz(observed), return; end
Kt = timeFunction(timeParameters,abs(t-t')) ./ timeParameters(1);
Ks = spaceFunction(spaceParameters,distances(X,X));
s = 1./sqrt(noise);
[U,lambda] = eig(symmetric(s.*Kt.*s'),'vector');
[V,mu] = eig(symmetric(Ks),'vector');
% A kernel that is not positive semidefinite keeps the dense path.
if min(lambda) < -1e-9*max(abs(lambda)) || min(mu) < -1e-9*max(abs(mu)), return; end
E = 1./(max(lambda,0)*max(mu,0)' + 1);
op = struct('kind','separable','t',t,'X',X,'observed',logical(observed),'missing',missing, ...
    'n',nnz(observed),'nt',nt,'np',np,'Kt',Kt,'Ks',Ks,'noise',noise,'s',s,'U',U,'V',V,'E',E, ...
    'timeFunction',timeFunction,'timeParameters',timeParameters, ...
    'spaceFunction',spaceFunction,'spaceParameters',spaceParameters,'schur',[]);
if m > 0
    [mt,mp] = ind2sub([nt np],missing);
    schur = zeros(m);
    for i = 1:nt
        Q = (s(mt).*U(mt,i)) .* V(mp,:) .* sqrt(E(i,:));
        schur = schur + Q*Q';
    end
    [op.schur,bad] = chol(symmetric(schur),'lower');
    if bad, op = []; end
end
end

function K = symmetric(K), K = (K+K')/2; end
function d = distances(A,B)
d = abs(A(:,1)-B(:,1)');
if size(A,2) == 2, d = sqrt(d.^2 + (A(:,2)-B(:,2)').^2); end
end
