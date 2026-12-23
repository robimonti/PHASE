function [Kt,Ks] = separableCross(op,tq,Xq)
%SEPARABLECROSS Time and space factors of the target-observation covariance.
Kt = op.timeFunction(op.timeParameters,abs(double(tq(:))-op.t')) ./ op.timeParameters(1);
d = abs(Xq(:,1)-op.X(:,1)');
if size(Xq,2) == 2, d = sqrt(d.^2 + (Xq(:,2)-op.X(:,2)').^2); end
Ks = op.spaceFunction(op.spaceParameters,d);
end
