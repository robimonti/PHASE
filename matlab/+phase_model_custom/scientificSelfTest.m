function result=scientificSelfTest()
%SCIENTIFICSELFTEST Self-test of the custom model's scientific core.
%   RESULT = phase_model_custom.scientificSelfTest() checks, on synthetic
%   data: predicted variances against an independent covariance oracle,
%   cached whitening, exact fixed models, assigned parameter uncertainty,
%   the optional constant offset, rejection of invalid definitions, the
%   supplied DSC example and the expression/function source selector.
%   Run in MATLAB; it errors on the first failed assertion.
root=phase_model.projectRoot();addpath(fullfile(root,'matlab','science'));
stream=RandStream('mt19937ar','Seed',7101);
config=phase_model.defaultConfig();config.customParameters='[{"name":"a","value":0.02,"estimate":true}]';
definition=phase_model_custom.parseDefinition(config);
context=struct('origin',[0,0],'referenceDay',30);
[s,t]=ndgrid([0,40,90],[0,15,45,60]); c=[s(:),zeros(numel(s),1),s(:),t(:)];
ids=repmat((1:3)',4,1); y=0.03*(c(:,4)-30);
fit=phase_model_custom.fitDeterministic(definition,c,y,context);
assert(abs(fit.values-0.03)<1e-6);
settings=struct('dimension','1D','native',true,'timeParameters',[2,1/35^2], ...
 'spaceParameters',[2,1/80^2],'timeFunction',@(p,d)p(1)*exp(-p(2)*d.^2), ...
 'spaceFunction',@(p,d)p(1)*exp(-p(2)*d.^2));
C=phase_model_custom.kernel(c,c,settings)+0.2*eye(numel(y)); L=chol(C,'lower');
residual=struct('kind','STC','native',true,'settings',settings,'C',C,'factor',L,'alpha',C\(y-fit.mean));
q=[20,0,20,55;70,0,70,10;20,0,20,0]; q0=q;q0(:,4)=0;
p=phase_model_custom.predict(q,0,c,ids,fit,residual);
state=phase_model_custom.covarianceState(q,0,c,fit,residual);
phase_uncertainty.checkMarginals(state,sqrt(p.variance));
K=phase_model_custom.kernel(q,c,settings)-phase_model_custom.kernel(q0,c,settings);
W=K/C; H=q(:,4)*fit.L+W*(eye(numel(y))-fit.J*fit.L);
Kqq=phase_model_custom.kernel(q,q,settings)-phase_model_custom.kernel(q,q0,settings) ...
-phase_model_custom.kernel(q0,q,settings)+phase_model_custom.kernel(q0,q0,settings);
oracle=diag(Kqq-H*K'-K*H'+H*C*H');
assert(max(abs(p.variance-oracle))<1e-8);
assert(max(abs(p.variance-p.deterministicVariance-p.residualVariance-2*p.crossCovariance))<1e-8);
joint=[C,K';K,Kqq];[V,D]=eig((joint+joint')/2);
draws=V*diag(sqrt(max(diag(D),0)))*randn(stream,size(joint,1),20000);
errors=H*draws(1:numel(y),:)-draws(numel(y)+1:end,:);
assert(max(abs(var(errors,0,2)-oracle)./max(oracle,0.05))<0.04);
assert(p.variance(3)==0&&p.total(3)==0);
% Cached whitening must preserve every uncertainty component.
cached=residual;cached.parameterCovariance=fit.L*C*fit.L';
cached.whitenedJacobian=L\fit.J;
pc=phase_model_custom.predict(q,0,c,ids,fit,cached);
for field=fieldnames(p)'
    assert(max(abs(pc.(field{1})-p.(field{1})))<1e-10);
end
% Fixed exact model: no parameter estimation or assigned covariance.
config.customParameters='[{"name":"a","value":0.03,"estimate":false}]';
exact=phase_model_custom.fitDeterministic(phase_model_custom.parseDefinition(config),c,y,context);
pe=phase_model_custom.predict(q,0,c,ids,exact,residual);
assert(max(abs(pe.variance-diag(Kqq-W*K')))<1e-8);
assert(all(pe.deterministicVariance==0)&&all(pe.crossCovariance==0));
% External assigned parameter errors include their effect on residual fitting.
config.customParameters='[{"name":"a","value":0.03,"estimate":false,"std":0.02}]';
fixed=phase_model_custom.fitDeterministic(phase_model_custom.parseDefinition(config),c,y,context);
pf=phase_model_custom.predict(q,0,c,ids,fixed,residual);
expected=diag(Kqq-W*K'-K*W'+W*C*W')+0.02^2*(q(:,4)-W*(c(:,4)-30)).^2;
assert(max(abs(pf.variance-expected))<1e-8);
assert(max(abs(pf.variance-pf.deterministicVariance-pf.residualVariance-2*pf.crossCovariance))<1e-8);
config.customResidualMean='constant';
mixed=phase_model_custom.fitDeterministic(phase_model_custom.parseDefinition(config),c,y,context);
pm=phase_model_custom.predict(q,0,c,ids,mixed,residual);
Jexternal=c(:,4)-30;
Hm=W*(eye(numel(y))-ones(numel(y))/numel(y));
expected=diag(Kqq-Hm*K'-K*Hm'+Hm*C*Hm')+ ...
    0.02^2*(q(:,4)-W*(Jexternal-mean(Jexternal))).^2;
assert(max(abs(pm.variance-expected))<1e-7,'Mixed assigned/estimated parameter propagation failed.');
assert(abs(mixed.assignedSensitivity(1,1)+mean(Jexternal))<1e-6);
% Optional constant is fitted jointly, never secretly removed by covariance.
config.customParameters='[{"name":"a","value":0.02,"estimate":true}]';
config.customResidualMean='constant';
meanFit=phase_model_custom.fitDeterministic(phase_model_custom.parseDefinition(config),c,y+7,context);
assert(abs(mean(meanFit.mean-y)-7)<1e-5&&abs(mean(y+7-meanFit.mean))<1e-6);
assert(abs(meanFit.values(1)-0.03)<1e-6);
% Reject incompatible assigned covariance and estimated parameters.
config.customParameterCovariance='[[1]]'; mustFail(@()phase_model_custom.parseDefinition(config));
config.customParameterCovariance='[]';config.customResidualMean='model';
config.customExpression='a.*(-expm1(-t./tau))';
config.customParameters='[{"name":"a","value":3,"estimate":true,"lower":0,"upper":20},{"name":"tau","value":20,"estimate":true,"lower":1,"upper":150}]';
d=phase_model_custom.parseDefinition(config);yn=phase_model_custom.evaluate(d,[5;35],c,context);
nonlinear=phase_model_custom.fitDeterministic(d,c,yn,context);
assert(max(abs(nonlinear.values-[5;35]))<1e-3);
changed=yn;changed(2)=changed(2)+1e-4;
refit=phase_model_custom.fitDeterministic(d,c,changed,context);
assert(max(abs((refit.values-nonlinear.values)/1e-4-nonlinear.L(:,2)))<0.02);
% Supplied DSC example, using its printed coefficients and original units.
exampleDir=tempname;mkdir(exampleDir);
exampleCleanup=onCleanup(@()removeExample(exampleDir)); %#ok<NASGU>
exampleFile=fullfile(exampleDir,'DSC_quadratic_example.m');
writeExample(exampleFile);addpath(exampleDir);
assert(abs(DSC_quadratic_example(-0.01884026,-0.00542769,0,540,struct())-127.96285814570561)<1e-8);
config.customFunctionFile=exampleFile;
config.customParameters='[]';d=phase_model_custom.parseDefinition(config);
v=phase_model_custom.evaluate(d,[],[-0.01884026,-0.00542769,0,540],struct('origin',[0,0],'referenceDay',0));
assert(abs(v-127.96313029450918)<1e-8);
% Explicit source selection must ignore a retained inactive source.
config.customModelSource='function';config.customExpression='inactive invalid expression';
d=phase_model_custom.parseDefinition(config);
assert(~isempty(d.functionFile));
config.customModelSource='expression';config.customFunctionFile='/inactive/missing.m';
config.customExpression='0*t';d=phase_model_custom.parseDefinition(config);
assert(isempty(d.functionFile));
v=phase_model_custom.evaluate(d,[],[0 0 0 540],struct('origin',[0 0],'referenceDay',0));
assert(v==0);
config.customModelSource='function';config.customFunctionFile='';
mustFail(@() phase_model_custom.parseDefinition(config));
result=struct('ok',true,'message','Scientific tests passed: covariance oracle, Monte Carlo, assigned uncertainties, residual mean, nonlinear fit and DSC example.');
disp(result.message);
end
function mustFail(action)
%MUSTFAIL Assert that ACTION throws an error.
failed=false;try,action();catch,failed=true;end
assert(failed,'Invalid scientific model accepted.');
end

function writeExample(pathValue)
%WRITEEXAMPLE Write the DSC quadratic custom-model function to PATHVALUE.
lines={ ...
 'function z=DSC_quadratic_example(x,y,s,t,p) %#ok<INUSD>'
 '%DSC_QUADRATIC_EXAMPLE Rounded coefficients supplied in DSC.txt (t in days).'
 'c=polyval([2.5063e-9 -2.5302e-6 7.9440e-4 -9.1404e-2 36.816],t);'
 'a=polyval([-1.7911e-7 2.9430e-4 -1.4059e-1 15.275 777.24],t);'
 'b=polyval([2.5229e-7 -1.5958e-4 6.0671e-3 -4.291 2331.1],t);'
 'd=polyval([6.2785e-6 -1.1970e-2 6.5309 272.05 -265470],t);'
 'e=polyval([-1.1227e-5 1.4790e-2 -6.4103 884.75 63651],t);'
 'f=polyval([4.8031e-6 -5.5241e-4 -1.9996 1222.1 -168600],t);'
 'z=c+a.*x+b.*y+d.*x.*y+e.*x.^2+f.*y.^2;'
 'end'};
fid=fopen(pathValue,'w');
if fid<0,error('PHASE:SelfTestIO','Cannot write %s.',pathValue);end
fprintf(fid,'%s\n',lines{:});fclose(fid);
end

function removeExample(folder)
%REMOVEEXAMPLE Remove the temporary example folder from the path and disk.
if contains(path,folder),rmpath(folder);end
if isfolder(folder),rmdir(folder,'s');end
end
