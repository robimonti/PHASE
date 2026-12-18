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
end
