function prediction = predict(q,referenceDay,c,ids,fit,residual)
%PREDICT Predict displacement and its variance at query coordinates.
%   P = phase_model_custom.predict(Q, REFERENCEDAY, C, IDS, FIT, RESIDUAL)
%   combines the deterministic fit FIT (custom model plus optional
%   residual field) and the residual model RESIDUAL ('STC' collocation or
%   'DET' splines) at the query coordinates Q = [x y s t]. All values are
%   relative to REFERENCEDAY. C and IDS are the observation coordinates and
%   PS indices used for the fit.
%
%   P fields (one row per query, mm or mm^2):
%     total, deterministic, residual, customDeterministic, temporalTrend,
%     restoredTrend, variance, deterministicVariance, residualVariance and
%     crossCovariance (variance = det + res + 2*cross).
%
%   With F = Jq*L and G = W*(I - J*L), the total influence is H = F + G.
%     STC error covariance: Kqq - H*Koq - Kqo*H' + H*Cyy*H'
%     DET sampling covariance: H*N*H'
%   Assigned uncertainties of fixed parameters are added on top. Results
%   for nonlinear models rely on local derivatives.
reference=q; reference(:,4)=referenceDay;
[m,Jall]=phase_model_custom.evaluate(fit.definition,fit.values,q,fit.context);
[m0,J0all]=phase_model_custom.evaluate(fit.definition,fit.values,reference,fit.context);
Jq=Jall(:,fit.free)-J0all(:,fit.free);
m=m-m0;
customMean=m; temporalMean=zeros(size(m)); restoredMean=temporalMean;
if isfield(fit,'temporalTrend') && fit.temporalTrend.degree>0
    trend=fit.temporalTrend;
    if isfield(trend,'kind')
        Bq=phase_model_science.spaceTimeBasis(q,trend,referenceDay);
    else
        Bq=phase_model_science.trendBasis(q(:,4),referenceDay,trend.scale,trend.degree);
    end
    temporalMean=Bq*trend.coefficients;
    restore=true;
    if isfield(trend,'restore'),restore=trend.restore;end
    restoredMean=double(restore)*temporalMean;
    m=m+restoredMean;
    % Observation derivatives remain unchanged: the excluded field was still
    % estimated from those observations. Zero only its target contribution.
    Jq=[Jq double(restore)*Bq];
end
% Residual signal at the queries and its prior variance.
if strcmp(residual.kind,'STC')
    K=phase_model_custom.kernel(q,c,residual.settings) ...
        -phase_model_custom.kernel(reference,c,residual.settings);
    % Whiten once: avoid a second triangular solve and O(batch*n^2)
    % covariance multiplications. W*C=K gives the identical error equations.
    V=residual.factor\K';
    if isfield(residual,'whitenedJacobian'), whitenedJ=residual.whitenedJacobian;
    else, whitenedJ=residual.factor\fit.J; end
    WJ=V'*whitenedJ;
    stochastic=K*residual.alpha;
    t=q(:,4); t0=referenceDay;
    if isfield(residual,'native') && residual.native
        zero=residual.settings.timeFunction(residual.settings.timeParameters,0)* ...
            residual.settings.spaceFunction(residual.settings.spaceParameters,0)/residual.settings.timeParameters(1);
        temporal=residual.settings.timeFunction(residual.settings.timeParameters,abs(t-t0));
        targetVariance=2*(zero-temporal*residual.settings.spaceFunction(residual.settings.spaceParameters,0)/residual.settings.timeParameters(1));
    else
        d=abs(t-t0)/residual.settings.timeRange;
        if strcmp(residual.settings.timeKernel,'gaussian'), corr=exp(-d.^2); else, corr=exp(-d); end
        targetVariance=2*residual.settings.signalVariance*(1-corr);
    end
else
    B=residual.basis(q,residual.nativeState)-residual.basis(reference,residual.nativeState);
    W=B*residual.coefficientMap;
    stochastic=B*residual.coefficients;
    K=zeros(size(W)); targetVariance=zeros(size(q,1),1);
end
% Propagate the error of both stages, including their cross-covariance.
if strcmp(residual.kind,'STC')
    if isfield(residual,'parameterCovariance')
        Pfit=residual.parameterCovariance;
    else
        Pfit=fit.L*residual.C*fit.L';
    end
    base=targetVariance-sum(V.^2,1)';
    A=Jq-WJ;
    total=base+sum((A*Pfit).*A,2);
    deterministicVariance=sum((Jq*Pfit).*Jq,2);
    residualVariance=base+sum((WJ*Pfit).*WJ,2);
    cross=-sum((Jq*Pfit).*WJ,2);
    varianceScale=targetVariance;
else
F=Jq*fit.L;
G=W-(W*fit.J)*fit.L;
H=F+G;
if strcmp(residual.kind,'STC')
    HC=H*residual.C; FC=F*residual.C; GC=G*residual.C;
else
    HC=H*residual.noiseVariance;
    FC=F*residual.noiseVariance;
    GC=G*residual.noiseVariance;
end
total=targetVariance+sum(HC.*H,2)-2*sum(H.*K,2);
deterministicVariance=sum(FC.*F,2);
residualVariance=targetVariance+sum(GC.*G,2)-2*sum(G.*K,2);
cross=sum(FC.*G,2)-sum(F.*K,2);
varianceScale=sum(HC.*H,2);
end
% Contribution of the assigned uncertainty of fixed parameters.
if isfield(fit.definition,'assignedCovariance') && any(fit.definition.assignedCovariance(:))
    P=fit.definition.assignedCovariance;
    if isfield(residual,'assignedJacobian'), Jobs=residual.assignedJacobian;
    else, [~,Jobs]=phase_model_custom.evaluate(fit.definition,fit.values,c,fit.context); end
    sensitivity=zeros(size(fit.J,2),numel(fit.values));
    if isfield(fit,'assignedSensitivity'),sensitivity=fit.assignedSensitivity;end
    D=Jall-J0all+Jq*sensitivity;
    if strcmp(residual.kind,'STC')
        if isfield(residual,'whitenedAssignedJacobian')
            assignedJ=residual.whitenedAssignedJacobian;
        else
            assignedJ=residual.factor\(Jobs+fit.J*sensitivity);
        end
        R=-V'*assignedJ;
    else
        R=-W*(Jobs+fit.J*sensitivity);
    end
    Q=D+R;
    total=total+sum((Q*P).*Q,2);
    deterministicVariance=deterministicVariance+sum((D*P).*D,2);
    residualVariance=residualVariance+sum((R*P).*R,2);
    cross=cross+sum((D*P).*R,2);
end
scale=max([1;abs(targetVariance);abs(varianceScale)]);
if any(total < -1e-7*scale)
    error('PHASE:customVariance','Negative propagated variance beyond numerical precision.');
end
prediction=struct('customDeterministic',customMean,'temporalTrend',temporalMean,'restoredTrend',restoredMean,'total',m+stochastic,'deterministic',m,'residual',stochastic, ...
    'variance',max(total,0),'deterministicVariance',max(deterministicVariance,0), ...
    'residualVariance',residualVariance,'crossCovariance',cross);
end
