function [variance,P] = separableVariance(op,tq,Xq,Aq,Aobs,influence)
%SEPARABLEVARIANCE Prediction variance referenced to the first target epoch.
%   Same terms as the dense STC propagation: signal, collocation reduction,
%   error of the background actually fitted (INFLUENCE), and the covariance
%   with the same node at TQ(1). AQ is ordered space fastest. VARIANCE is
%   [size(Xq,1)*numel(tq) x 1], zero at the first epoch. P is the covariance
%   of the background coefficients.
nq = size(Xq,1); nqt = numel(tq);
P = influence*phase_model_science.separableApply(op,'multiply',influence'); P = (P+P')/2;
solved = phase_model_science.separableApply(op,'solve',Aobs);
F = Aq - reshape(permute(phase_model_science.separablePredict(op,solved,tq,Xq),[2 1 3]),nq*nqt,[]);
[Kt,Ks] = phase_model_science.separableCross(op,tq,Xq);
at = op.U'*(op.s.*Kt'); bs = op.V'*Ks';
own   = (bs.^2)'*(op.E'*(at.^2));             % Y'Y at each target
first = (bs.^2)'*(op.E'*(at.*at(:,1)));       % Y'Y with the first epoch
if ~isempty(op.schur)
    [mt,mp] = ind2sub([op.nt op.np],op.missing); m = numel(op.missing);
    chunk = max(1,floor(256*1024^2/(8*m*op.nt)));
    for a = 1:chunk:nq
        nodes = a:min(a+chunk-1,nq); T = zeros(m,numel(nodes),op.nt);
        for i = 1:op.nt
            T(:,:,i) = (op.s(mt).*op.U(mt,i)).*((op.V(mp,:).*op.E(i,:))*bs(:,nodes));
        end
        T = reshape(linsolve(op.schur,reshape(T,m,[]),struct('LT',true)),[],op.nt);
        T1 = reshape(T*at(:,1),m,[]);
        for q = 1:nqt
            Tq = reshape(T*at(:,q),m,[]);
            own(nodes,q) = own(nodes,q) - sum(Tq.^2,1)';
            first(nodes,q) = first(nodes,q) - sum(Tq.*T1,1)';
        end
    end
end
G = F*P; node = repmat((1:nq)',nqt,1);
s0 = op.spaceParameters(1);
k1 = op.timeFunction(op.timeParameters,abs(tq(:)'-tq(1)))/op.timeParameters(1)*op.spaceFunction(op.spaceParameters,0);
total = s0 - own(:) + sum(G.*F,2);
cross = reshape(repmat(k1,nq,1)-first,[],1) + sum(F.*G(node,:),2);
variance = total + total(node) - 2*cross;
variance(1:nq) = 0;
end
