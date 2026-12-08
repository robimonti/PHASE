function [state,B,M]=selectResidualField(c,r,ids,dimension,referenceDay,config)
%SELECTRESIDUALFIELD Choose a smooth space-time mean for custom-model residuals.
%   [STATE, B, M] = phase_model_science.selectResidualField(C, R, IDS,
%   DIMENSION, REFERENCEDAY) looks for a low-dimensional deterministic field
%   that explains a drift left in the residuals R of a custom model.
%   [...] = phase_model_science.selectResidualField(..., CONFIG) also uses
%   CONFIG.stopCheck and CONFIG.progressCallback.
%
%   Inputs:
%     c            - Observation coordinates [x y s t] (m, m, m, days).
%     r            - Residuals [mm], one per row of C.
%     ids          - PS index of each row.
%     dimension    - '1D' (uses chainage s) or '2D' (uses x, y).
%     referenceDay - Epoch at which the field is zero.
%
%   Outputs:
%     state - Field description for phase_model_science.spaceTimeBasis:
%             degree (time), spatialDegree, spatialKind, spatialIntervals,
%             lambda, coefficients, candidates, selected and reason.
%             degree == 0 means that no field was accepted.
%     B     - Basis evaluated at C (B*state.coefficients is the field).
%     M     - Exact linear map from R to the coefficients, used to
%             propagate uncertainty.
%
%   Candidates combine time degree 1-2 with a spatial polynomial of degree
%   0-2 or cubic splines with 2-4 intervals, each with a ridge penalty.
%   They are scored by 5-fold blocked cross-validation on contiguous time
%   blocks and, separately, on spatial blocks along the main PS axis.
%   A field is accepted only if it reduces the temporal error by 10%, among
%   near-equivalent fields the simplest one wins, and its amplitude must
%   reach max(0.5 mm, 10% of the residual RMS). Scores are descriptive and
%   conditional on the upstream fit; they are not significance tests.
%   At least 10 epochs and 6 PS are required.
%
%   See also phase_model_custom.augmentTemporalTrend.
if nargin<6,config=struct();end
addpath(fullfile(phase_model_beta.projectRoot(),'MatlabFunctions'));
if strcmp(dimension,'1D'),z=c(:,3);else,z=c(:,1:2);end
[point,first,group]=unique(ids);positions=z(first,:);
origin=mean(positions,1);spatialScale=max(range(positions,1),1);
state=struct('kind','space-time residual field','dimension',dimension,'degree',0, ...
    'spatialDegree',0,'spatialKind','polynomial','spatialIntervals',0, ...
    'spatialBounds',[min((positions-origin)./spatialScale);max((positions-origin)./spatialScale)],'origin',origin,'spatialScale',spatialScale, ...
    'timeScale',max(range(c(:,4)),1),'coefficients',[],'lambda',0, ...
    'policy','Automatic residual field: temporal selection; spatial coverage diagnostics', ...
    'selectionScope','Conditional on the upstream custom fit and retained outlier mask; not proof of stationarity.');
B=zeros(numel(r),0);M=zeros(0,numel(r));
[dates,~,epoch]=unique(c(:,4));
if numel(dates)<10||numel(point)<6
    state.reason='Insufficient independent locations/epochs for blocked field selection.';return
end
% Spatial folds are contiguous along the first principal axis, not random PS.
[~,~,V]=svd((positions-origin)./spatialScale,'econ');
projection=((positions-origin)./spatialScale)*V(:,1);
[distinctProjection,~,projectionGroup]=unique(projection);
spatial=min(5,ceil(projectionGroup*5/numel(distinctProjection)));
distinctPositions=size(unique(positions,'rows'),1);
folds=[min(5,ceil(epoch*5/numel(dates))),spatial(group)];
counts=accumarray(group,1);weights=1./counts(group);weights=weights/mean(weights);
base=zeros(2,5);
for axis=1:2
    for fold=1:5
        test=folds(:,axis)==fold;base(axis,fold)=weightedMSE(r(test),weights(test));
    end
end
% Score every identifiable candidate and ridge parameter.
records=struct('timeDegree',{},'spatialDegree',{},'spatialKind',{},'spatialIntervals',{},'lambda',{},'timeRatio',{},'spaceRatio',{},'score',{},'coefficientCount',{});
for timeDegree=1:2
    for candidate=1:6
        phase_model_custom.checkStop(config);
        phase_model_custom.reportProgress(config,54+((timeDegree-1)*6+candidate)/12, ...
            sprintf('Validating residual mean field: time degree %d, spatial candidate %d / 6',timeDegree,candidate));
        trial=state;trial.degree=timeDegree;spaceDegree=min(candidate-1,2);
        trial.spatialDegree=spaceDegree;
        if candidate>3
            if any(diff(state.spatialBounds,1,1)<=1e-10),continue;end
            spaceDegree=3;trial.spatialDegree=3;
            trial.spatialKind='native cubic splines';trial.spatialIntervals=candidate-2;
        end
        A=phase_model_science.spaceTimeBasis(c,trial,referenceDay);p=size(A,2);
        % Spatial geometry and sample size must identify every retained term.
        if distinctPositions<max(6,2*p/timeDegree)||rank(A)<p,continue;end
        for lambda=[0 1e-6 1e-5 1e-4 .001 .01 .1 1]
            phase_model_custom.checkStop(config);
            losses=nan(2,5);
            for axis=1:2
                for fold=1:5
                    test=folds(:,axis)==fold;train=~test;
                    if nnz(train)<4*p||rank(A(train,:))<p,continue;end
                    beta=solve(A(train,:),r(train),weights(train),lambda);
                    losses(axis,fold)=weightedMSE(r(test)-A(test,:)*beta,weights(test));
                end
            end
            if any(~isfinite(losses(1,:))),continue;end
            ratio=sum(losses,2)./max(sum(base,2),eps);
            records(end+1)=struct('timeDegree',timeDegree,'spatialDegree',spaceDegree, ...
                'spatialKind',trial.spatialKind,'spatialIntervals',trial.spatialIntervals, ...
                'lambda',lambda,'timeRatio',ratio(1),'spaceRatio',ratio(2), ...
                'score',ratio(1),'coefficientCount',p); %#ok<AGROW>
        end
    end
end
state.candidates=records;
if isempty(records),state.reason='No identifiable field passed temporal validation geometry.';return;end
acceptable=find([records.timeRatio]<.9);
if isempty(acceptable),state.reason='No field improved blocked temporal error by at least 10 percent.';return;end
best=min([records(acceptable).score]);
shortlist=acceptable([records(acceptable).score]<=1.1*best+1e-8);
% Among temporally equivalent models prefer the simplest spatial field.
% Spatial holdouts then guide its regularisation, without vetoing observed drift.
countsShort=[records(shortlist).coefficientCount];
shortlist=shortlist(countsShort==min(countsShort));
spatialScores=[records(shortlist).spaceRatio];spatialScores(~isfinite(spatialScores))=Inf;
[~,ordering]=sortrows([spatialScores' [records(shortlist).timeRatio]'],[1 2]);
chosen=records(shortlist(ordering(1)));
state.degree=chosen.timeDegree;state.spatialDegree=chosen.spatialDegree;state.spatialKind=chosen.spatialKind;
state.spatialIntervals=chosen.spatialIntervals;state.lambda=chosen.lambda;
B=phase_model_science.spaceTimeBasis(c,state,referenceDay);
[beta,M]=solve(B,r,weights,state.lambda);
if any(~isfinite(beta))
    state.degree=0;B=zeros(numel(r),0);M=zeros(0,numel(r));
    state.reason='Selected field was numerically ill-conditioned.';return
end
if sqrt(weightedMSE(B*beta,weights))<max(.5,.1*sqrt(weightedMSE(r,weights)))
    state.degree=0;B=zeros(numel(r),0);M=zeros(0,numel(r));
    state.reason='Validated correction was too small to justify additional mean terms.';return
end
state.coefficients=beta;state.selected=chosen;
state.spatialPredictionNeedsReview=~isfinite(chosen.spaceRatio)||chosen.spaceRatio>=1;
state.spatialValidationRole='Diagnostic of prediction in withheld regions; does not veto removal of observed temporal drift.';
state.reason='Temporal validation selects the simplest supported field; spatial validation guides regularisation among equivalent temporal fits.';
end
function [beta,M]=solve(A,y,w,lambda)
%SOLVE Weighted ridge least squares through QR; also returns the linear map.
%   Returns NaN when the system is ill-conditioned (rcond < 1e-8).
% Penalise scaled spatial/time coefficients, while retaining exact sensitivity.
rootWeight=sqrt(w/sum(w));
[Q,R]=qr([rootWeight.*A;sqrt(lambda)*eye(size(A,2))],0);
if rcond(R)<1e-8
    beta=nan(size(A,2),1);M=nan(size(A,2),numel(y));return
end
M=R\(Q(1:size(A,1),:)'.*rootWeight');beta=M*y;
end
function value=weightedMSE(y,w)
%WEIGHTEDMSE Weighted mean of squared values.
value=sum(w.*y.^2)/max(sum(w),eps);
end
