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
verifyNativeStorage();

end

function verifyNativeStorage()
% Build the observation covariance with the original 7.6.3 single
% rounding. Compare dense, compact, and forced multi-panel factors with
% interpolated operators that mix nodes and epochs.
t = (0:14)';
x = (0:17)';
[tt,xx] = ndgrid(t,x);
obs = [tt(:),xx(:)];
y = sin(obs(:,1)/7) + cos(obs(:,2)/8);
kernel = @(p,lag) p(1)*exp(-lag/p(2));
p = [1 5];
[qt,qx] = ndgrid([0;3;5;9;12],[2;9;14]);
q = [qt(:),qx(:)];
A = [ones(size(obs,1),1) obs(:,1)/14];
Aq = [ones(size(q,1),1) q(:,1)/14];
original = single(kernel(p,abs(obs(:,1)-obs(:,1)')) .* ...
    kernel(p,abs(obs(:,2)-obs(:,2)')));
diagonal = 1:size(original,1)+1:numel(original);
original(diagonal) = original(diagonal) + 0.3;
L = chol(double(original),'lower');
[P,Z] = phase_model_science.backgroundCovariance(A\eye(size(obs,1)),A,L);
old = phase_uncertainty.nativeCollocation(q,Aq,obs,L,Z,P,kernel,p,kernel,p,5);
recipe = rmfield(old,'factor');
recipe.schema = 2;
recipe.covarianceDiagonal = double(diag(original));
path = [tempname '.mat'];
cleanupFile = onCleanup(@() delete(path)); %#ok<NASGU>
save(path,'recipe','-v7.3');
saved = load(path,'recipe');
recipe = saved.recipe;
[blocked,~,cleanupFactor] = phase_uncertainty.factorNative(recipe,false,0); %#ok<NASGU>
blockedState = recipe;
blockedState.factor = blocked;
blockedState = phase_uncertainty.cacheNativeCross(blockedState);

% Compare the original mixed-precision multiplication with the production
% path, which fills the cross covariance in the weight precision.
cross = kernel(p,abs(q(:,1)-obs(:,1)')) .* kernel(p,abs(q(:,2)-obs(:,2)'));
weights = original \ single(y);
oldDisplacement = reshape(cross*weights,5,[]);
oldDisplacement = oldDisplacement - oldDisplacement(1,:);
newDisplacement = reshape(phase_model_science.nativePrediction( ...
    q,obs,weights,kernel,p,kernel,p),5,[]);
newDisplacement = newDisplacement - newDisplacement(1,:);
assert(isequal(oldDisplacement,newDisplacement));

identity = speye(size(q,1));
oldCovariance = phase_uncertainty.propagate(old,identity);
std = sqrt(diag(oldCovariance));
phase_uncertainty.checkMarginals(recipe,std);
W = [identity(1,:); .65*identity(3,:) + .35*identity(8,:); ...
    .2*identity(9,:) + .8*identity(15,:)];
V = identity([2,4,11],:);
oldGroup = phase_uncertainty.propagate(old,{W,V});
current = phase_uncertainty.propagate(blockedState,{W,V});
for k = 1:numel(current)
    assert(max(abs(oldGroup{k}-current{k}),[],'all')<1e-10);
end
end
