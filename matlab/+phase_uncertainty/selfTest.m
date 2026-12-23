function selfTest()
%SELFTEST Compare single-sample variances with a small independent oracle.
%   Use a known, zero-mean signal and 3 noisy observations. Subtract the
%   first prediction exactly as in the engines. No model run is needed.
obs = [0;2;4];
q = [1;3;5];
kernel = @(p,lag) p(1)*exp(-lag/p(2));
cov = @(a,b) kernel([1 2],abs(a-b.'));
L = chol(cov(obs,obs)+.2*eye(3),'lower');
Y = L\cov(obs,q);
posterior = cov(q,q)-Y.'*Y;
reference = eye(3)-[1;1;1]*[1 0 0];
sigma = sqrt(diag(reference*posterior*reference.'));
native = phase_uncertainty.nativeCollocation([q zeros(3,1)],zeros(3,1), ...
    [obs zeros(3,1)],L,zeros(3,1),0,kernel,[1 2],kernel,[1 2],1);
phase_uncertainty.checkMarginals(native,sigma);
compact = rmfield(native,{'observations','factor'});
compact.whitenedTargets = Y;
phase_uncertainty.checkMarginals(compact,sigma);
% Custom STC forms its differences before whitening the cross covariance.
custom = rmfield(native,{'referenceRows'});
custom.kind = 'customSTC';
custom.referenceDay = q(1);
custom.coordinates = [zeros(3,3) q];
custom.observations = [zeros(3,3) obs];
custom.settings = struct('dimension','1D','native',true,'timeParameters',[1 2], ...
    'spaceParameters',[1 2],'timeFunction',kernel,'spaceFunction',kernel);
phase_uncertainty.checkMarginals(custom,sigma);
design = [0 0;1 2;1 3];
P = [.5 -.1;-.1 .3];
phase_uncertainty.checkMarginals(phase_uncertainty.linear(design,P), ...
    sqrt(diag(design*P*design.')));
verifySeparable();
end

function verifySeparable()
%VERIFYSEPARABLE The compact STC state gives the dense joint covariance.
%   Two locations, rejected observations, epoch noise and a fitted background.
rng(5); t = (0:7)'*12; X = 300*rand(6,2); observed = rand(8,6) > .15;
kt = @(p,h) p(1)*exp(-p(2)*h.^2); a = [3 1/40^2]; b = [3 1/150^2];
noise = .5*ones(8,1); noise(1) = .05;
[I,J] = ndgrid(1:8,1:6); obs = [t(I(observed)) X(J(observed),:)];
lag = @(u,v) hypot(u(:,2)-v(:,2)',u(:,3)-v(:,3)');
C = kt(a,abs(obs(:,1)-obs(:,1)')).*kt(b,lag(obs,obs))/a(1) + diag(noise(I(observed)));
L = chol((C+C')/2,'lower');
A = [ones(size(obs,1),1) obs(:,1)/50]; influence = (A'*A)\A'; Pb = influence*C*influence';
tq = (0:12:84)'; Xq = [40 60;220 150;400 90];
q = [repelem(tq,3) repmat(Xq,numel(tq),1)]; design = [ones(size(q,1),1) q(:,1)/50];
dense = phase_uncertainty.nativeCollocation(q,design,obs,L,L\A,Pb,kt,a,kt,b,3);
op = phase_model_science.separableFactor(t,X,observed,kt,a,kt,b,noise);
[variance,P] = phase_model_science.separableVariance(op,tq,Xq,design,A,influence);
compact = phase_uncertainty.separableCollocation(q,design,op,A,P,3);
W = randn(5,size(q,1));
expected = phase_uncertainty.propagate(dense,W);
assert(max(abs(phase_uncertainty.propagate(compact,W)-expected),[],'all') < 1e-8*max(abs(expected),[],'all'));
phase_uncertainty.checkMarginals(compact,sqrt(max(variance,0)));
end
