function selfTest()
%SELFTEST Self-test of trend removal, restoration and uncertainty propagation.
%   phase_model_science.selfTest() checks, on synthetic data, that a known
%   quadratic trend is removed and restored, that the two-stage derivatives
%   and predicted variances match independent oracles, that the temporal
%   diagnostic picks the right degree, and that constrainCovariance honours
%   the requested range bounds for every kernel family.
%   Run in MATLAB; it errors on the first failed assertion.
addpath(fullfile(phase_model.projectRoot(),'matlab','science'));
c=phase_model.defaultConfig();c.temporalTrend='quadratic';c.customResidualField='common';
c.customExpression='a*t+b.*sin(t/90)';
c.customParameters='[{"name":"a","value":0.02,"estimate":true,"std":null},{"name":"b","value":0.2,"estimate":false,"std":0.1}]';
d=phase_model_custom.parseDefinition(c);times=0:30:600;
[s,t]=ndgrid([0 40 90],times);points=[s(:),zeros(numel(s),1),s(:),t(:)];
context=struct('origin',[0 0],'referenceDay',180,'times',times, ...
    'xy',[0 0;40 0;90 0]);ids=repmat((1:3)',numel(times),1);
y=0.03*(points(:,4)-180)+0.0002*(points(:,4).^2-180^2) ...
    +0.2*(sin(points(:,4)/90)-sin(2));
fit=phase_model_custom.fitDeterministic(d,points,y,context);
fit=phase_model_custom.augmentTemporalTrend(fit,points,y,ids,c,'');
assert(max(abs(y-fit.mean))<1e-6,'Known deterministic trend was not removed.');
assert(fit.temporalTrend.degree==2);
% Numerical derivative of BOTH stages, including their shared observations.
changed=y;changed(5)=changed(5)+1e-4;
refit=phase_model_custom.fitDeterministic(d,points,changed,context);
refit=phase_model_custom.augmentTemporalTrend(refit,points,changed,ids,c,'');
actual=[refit.values(refit.free)-fit.values(fit.free); ...
    refit.temporalTrend.coefficients-fit.temporalTrend.coefficients]/1e-4;
assert(max(abs(actual-fit.L(:,5)))<1e-3);
settings=struct('dimension','1D','native',true,'timeParameters',[2,1/70^2], ...
    'spaceParameters',[2,1/80^2],'timeFunction',@(p,h)p(1)*exp(-p(2)*h.^2), ...
    'spaceFunction',@(p,h)p(1)*exp(-p(2)*h.^2));
C=phase_model_custom.kernel(points,points,settings)+0.2*eye(numel(y));
residual=struct('kind','STC','native',true,'settings',settings,'C',C, ...
    'factor',chol(C,'lower'),'alpha',C\(y-fit.mean));
q=[20 0 20 550;70 0 70 90;20 0 20 0];q0=q;q0(:,4)=0;
p=phase_model_custom.predict(q,0,points,ids,fit,residual);
expected=0.03*q(:,4)+0.0002*q(:,4).^2+0.2*sin(q(:,4)/90);
assert(max(abs(p.total-expected))<1e-6,'Trend was not restored at the requested reference.');
assert(max(abs(p.total-p.customDeterministic-p.temporalTrend-p.residual))<1e-10);
[~,J]=phase_model_custom.evaluate(d,fit.values,q,context);
[~,J0]=phase_model_custom.evaluate(d,fit.values,q0,context);
Jq=[J(:,fit.free)-J0(:,fit.free),phase_model_science.trendBasis(q(:,4),0,fit.temporalTrend.scale,2)];
K=phase_model_custom.kernel(q,points,settings)-phase_model_custom.kernel(q0,points,settings);
W=K/C;H=W+(Jq-W*fit.J)*fit.L;
Kqq=phase_model_custom.kernel(q,q,settings)-phase_model_custom.kernel(q,q0,settings) ...
    -phase_model_custom.kernel(q0,q,settings)+phase_model_custom.kernel(q0,q0,settings);
[~,Jobs]=phase_model_custom.evaluate(d,fit.values,points,context);
Q=J-J0+Jq*fit.assignedSensitivity-W*(Jobs+fit.J*fit.assignedSensitivity);
oracle=diag(Kqq-H*K'-K*H'+H*C*H'+Q*d.assignedCovariance*Q');
assert(max(abs(p.variance-oracle))<1e-8,'Trend propagation lost a cross-covariance term.');
assert(max(abs(p.variance-p.deterministicVariance-p.residualVariance-2*p.crossCovariance))<1e-8);
assert(p.total(3)==0&&p.variance(3)==0);
% Blocked validation recognizes a large quadratic mean; a zero series is unchanged.
info=phase_model_science.temporalDiagnostic(times,repmat(0.0002*times.^2,3,1));
assert(info.suggestedDegree==2);
info=phase_model_science.temporalDiagnostic(times,zeros(3,numel(times)));
assert(info.suggestedDegree==0);
% Bounds use e-folding lengths for all native kernel families.
lags=(0:10:300)';weights=ones(size(lags));
for family={'gaussian','exponential','gaussian_cosine'}
    model=family{1};power=2;
    if strcmp(model,'exponential'),power=1;fun=@(p,h)p(1)*exp(-p(2)*h);
    elseif strcmp(model,'gaussian'),fun=@(p,h)p(1)*exp(-p(2)*h.^2);
    else,fun=@(p,h)p(1)*exp(-p(2)*h.^2).*cos(p(3)*h*pi/2);end
    coeff=[3;1/150^power];if strcmp(model,'gaussian_cosine'),coeff(3)=0.01;end
    [native,info]=phase_model_science.constrainCovariance(coeff,fun,lags,fun(coeff,lags),weights,model,struct(),'Space');
    assert(isequal(native,coeff)&&~info.enabled);
    opts=struct('correlationSpace',50,'correlationTolerance',20,'correlationSpaceMax',55);
    [bounded,info]=phase_model_science.constrainCovariance(coeff,fun,lags,fun(coeff,lags),weights,model,opts,'Space');
    assert(info.enabled&&bounded(2)^(-1/power)>=40-1e-6&&bounded(2)^(-1/power)<=55+1e-6);
end
% Opposite local trends have zero AOI mean but negative long-lag products.
symmetric=[times-mean(times);-(times-mean(times))];
assert(max(abs(mean(symmetric,1)))==0);
[products,~,~]=f1DEmpCovEst_accum(symmetric(1,:),times,30,false);
assert(products(end,1)/products(end,2)<0);
verifySeparable();
verifySpatialBin();
disp('Residual controls passed: remove/restore, shared-data uncertainty, blocked diagnostics, native/manual ranges.');
end

function verifySpatialBin()
%VERIFYSPATIALBIN Automatic distance bins and kernel fit with few bins.
% The width depends on the distances between points, not on where they are.
[x,y]=ndgrid(0:10:160,0:10:40);xy=[x(:),y(:)];
width=automaticSpatialBin(xy);
assert(width>=10&&width<=hypot(160,40)/16+1e-9);
assert(abs(automaticSpatialBin(xy+[5.0e5 5.0e6])-width)<1e-6);
% A known kernel is recovered; the covariance at lag 0 also holds the noise.
lags=(0:20:200)';for power=1:2
    kernel=@(c,h)c(1)*exp(-c(2)*h.^power);truth=[3;80^-power];
    c=covarianceFallback(lags,kernel(truth,lags)+(lags==0),ones(size(lags)),kernel,power);
    assert(abs(c(1)/3-1)<0.05&&abs(c(2)^(-1/power)/80-1)<0.05);
end
end

function verifySeparable()
% The separable solver matches dense double-precision algebra, with missing
% observations and an epoch-dependent noise.
rng(3); nt=14; np=12; t=(0:nt-1)'*12; X=800*rand(np,2); observed=rand(nt,np)>0.12;
kt=@(p,l) p(1)*exp(-p(2)*l.^2); a=[2 1/60^2]; b=[2 1/400^2]; noise=0.4*ones(nt,1); noise(3)=0.04;
[T,I]=ndgrid(t,1:np); D=@(A,B) sqrt((A(:,1)-B(:,1)').^2+(A(:,2)-B(:,2)').^2);
to=T(observed); Xo=X(I(observed),:); nv=repmat(noise,1,np);
C=kt(a,abs(to-to')).*kt(b,D(Xo,Xo))/a(1)+diag(nv(observed)); n=numel(to);
op=phase_model_science.separableFactor(t,X,observed,kt,a,kt,b,noise);
M=[ones(n,1) to/100 randn(n,1)];
assert(max(abs(phase_model_science.separableApply(op,'solve',M)-C\M),[],'all')<1e-9);
assert(max(abs(phase_model_science.separableApply(op,'multiply',M)-C*M),[],'all')<1e-9);
W=phase_model_science.separableApply(op,'whiten',M);
assert(max(abs(W'*W-M'*(C\M)),[],'all')<1e-9);
R=phase_model_science.separableApply(op,'rows',W');
assert(max(abs(R-M'/C),[],'all')<1e-9);
tq=(0:9:150)'; Xq=800*rand(5,2); [Iq,Tq]=ndgrid(1:5,tq); Aq=[ones(numel(Tq),1) Tq(:)/100]; Ao=M(:,1:2);
influence=(Ao'*Ao)\Ao'; v=phase_model_science.separableVariance(op,tq,Xq,Aq,Ao,influence);
Xt=Xq(Iq(:),:); K=kt(a,abs(Tq(:)-to')).*kt(b,D(Xt,Xo))/a(1); F=Aq-K*(C\Ao);
E=kt(a,abs(Tq(:)-Tq(:)')).*kt(b,D(Xt,Xt))/a(1)-K*(C\K')+F*(influence*C*influence')*F';
B=eye(numel(Tq)); B=B-B(repmat((1:5)',numel(tq),1),:);
assert(max(abs(v-diag(B*E*B')))<1e-9);
end
