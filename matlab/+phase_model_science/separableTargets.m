function Y = separableTargets(op,targets,W)
%SEPARABLETARGETS Whitened cross-covariance of combinations of targets.
%   Y = separableTargets(OP,TARGETS,W) returns the whitened C_oq*W' of the
%   solver OP (see separableFactor), so that Y'*Y = W*C_qo*inv(C)*C_oq*W'.
%   TARGETS is [time chainage] or [time x y]; W has one column per target.
%   The product stays separable: no target-by-observation matrix is formed.
[Kt,Ks] = phase_model_science.separableCross(op,targets(:,1),targets(:,2:end));
M = zeros(op.n,size(W,1));
for k = 1:size(W,1)
    z = Kt'*(W(k,:)'.*Ks);
    M(:,k) = z(op.observed);
end
Y = phase_model_science.separableApply(op,'whiten',M);
end
