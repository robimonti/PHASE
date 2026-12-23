function values = separablePredict(op,weights,tq,Xq)
%SEPARABLEPREDICT Cross-covariance times WEIGHTS on a TQ-by-XQ grid.
%   Returns [numel(tq) x size(Xq,1) x columns of WEIGHTS].
[Kt,Ks] = phase_model_science.separableCross(op,tq,Xq);
values = zeros(numel(tq),size(Xq,1),size(weights,2));
for k = 1:size(weights,2)
    z = zeros(op.nt,op.np); z(op.observed) = double(weights(:,k));
    values(:,:,k) = Kt*z*Ks';
end
end
