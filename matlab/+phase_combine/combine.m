function result = combine(models, options)
%COMBINE East, north and up displacement from line-of-sight models.
%   RESULT = phase_combine.combine(MODELS, OPTIONS) combines two or more
%   Displacement Modeling results (phase_combine.readModel) of different
%   viewing geometries, node by node and epoch by epoch:
%
%     d_LOS,k = a_k · [d_E d_N d_U]'   (a_k: phase_project.losVector)
%
%   solved by weighted least squares with weights 1/sigma_k^2 from the model
%   standard deviations. In '2D' mode d_N is assumed zero and only east and
%   up are estimated; '3D' needs a geometry that sees north (see
%   phase_combine.check, which also chooses the mode).
%
%   Steps: the nodes are those of the first model (the others are
%   interpolated onto them when they differ, 2D only); the epochs are
%   regular, OPTIONS.stepDays apart, over the common period, with each
%   model's series and standard deviation interpolated linearly in time
%   (modelled series are smooth); displacements restart from zero at the
%   first common epoch.
%
%   Uncertainty (conservative): the models give standard deviations but not
%   the covariance between epochs, so the displacement referenced to the
%   first epoch, d(t) - d(t0), is given the variance s(t)^2 + s(t0)^2. This
%   is an upper bound when the epochs of a model are positively correlated,
%   as for smooth modelled series; linear interpolation of the standard
%   deviations is an upper bound too. At the first epoch displacement and
%   standard deviation are exactly 0. The rigorous propagation needs the
%   temporal covariance of each model (planned).
%
%   RESULT fields: mode, components (e.g. {'east','up'}), pointId, lonlat,
%   xy, dates, displacement and std (nodes x epochs x components, mm),
%   velocity (nodes x components, mm/year, from a linear fit), northLeakage
%   (2D: nodes x 2, east and up obtained from 1 mm of real north motion,
%   with the weights of the last epoch), northLeakageByEpoch (2D: nodes x
%   epochs x 2, with the weights of each epoch),
%   amplification, sources (label, folder, orbit, headingDeg,
%   incidenceMeanDeg), report (phase_combine.check), options and grid
%   (projDim, epsgCode, gridResolution, gridSize, gridOrigin).
%
%   Errors PHASE_Combine:notCombinable with the first error of the check.
if nargin < 2, options = struct(); end
options = phase_combine.defaultOptions(options);
if isstruct(models), models = num2cell(models); end
report = phase_combine.check(models,options);
if ~report.ok
    errors = report.messages(strcmp({report.messages.level},'error'));
    error('PHASE_Combine:notCombinable','%s',errors(1).text);
end
first = models{1};
nNodes = size(first.xy,1);
nModels = numel(models);

% Common epochs.
% A regular step throughout: the temporal model of PHASE Model assumes it,
% so the last days of the common period after the last step are left out.
dates = report.commonStart:caldays(options.stepDays):report.commonEnd;
nEpochs = numel(dates);

% Every model on the common nodes and epochs.
los = zeros(nModels,3,nNodes);
d = zeros(nModels,nEpochs,nNodes);
s = zeros(nModels,nEpochs,nNodes);
for k = 1:nModels
    m = models{k};
    [disp_,std_] = onEpochs(m,dates);
    incidence = m.incidenceDeg(:);
    if ~report.nodesMatch(k)
        disp_ = onNodes(m.xy,disp_,first.xy);
        std_ = onNodes(m.xy,std_,first.xy);
        incidence = phase_project.pointGeometry(m.lonlat(:,1),m.lonlat(:,2),incidence, ...
            first.lonlat(:,1),first.lonlat(:,2));
    end
    disp_ = disp_ - disp_(:,1);
    std_ = sqrt(std_.^2 + std_(:,1).^2);   % conservative, see above
    std_(:,1) = 0;
    los(k,:,:) = reshape(phase_project.losVector(incidence,m.headingDeg,m.lookSide)',1,3,nNodes);
    d(k,:,:) = reshape(disp_',1,nEpochs,nNodes);
    s(k,:,:) = reshape(std_',1,nEpochs,nNodes);
end

if strcmp(report.mode,'3D')
    columns = 1:3; components = {'east','north','up'};
else
    columns = [1 3]; components = {'east','up'};
end
A = los(:,columns,:);                                   % models x m x nodes
nComp = numel(columns);

% Weights: 1/sigma^2; a model without a usable sigma weighs as the mean.
w = 1 ./ s.^2;
bad = ~isfinite(w) | w <= 0;
if any(bad(:))
    meanW = mean(w(~bad),'all');
    if isempty(meanW) || ~isfinite(meanW), meanW = 1; end
    w(bad) = meanW;
end
w(~isfinite(d)) = 0;
d(~isfinite(d)) = 0;

displacement = NaN(nNodes,nEpochs,nComp);
sigma = NaN(nNodes,nEpochs,nComp);
leakage = NaN(nNodes,nEpochs,2);
northColumn = los(:,2,:);                               % models x 1 x nodes
% First epoch: every series is zero there by construction, with no
% uncertainty (nodes the combination cannot resolve stay NaN below).
for e = 2:nEpochs
    we = reshape(w(:,e,:),nModels,1,nNodes);
    de = reshape(d(:,e,:),nModels,1,nNodes);
    Aw = A .* we;
    N = pagemtimes(A,'transpose',Aw,'none');            % m x m x nodes
    b = pagemtimes(Aw,'transpose',de,'none');           % m x 1 x nodes
    singular = arrayfun(@(i) rcond(N(:,:,i)),1:nNodes) < 1e-10;
    N(:,:,singular) = repmat(eye(nComp),1,1,nnz(singular));
    x = pagemldivide(N,b);
    covariance = pageinv(N);
    x(:,:,singular) = NaN; covariance(:,:,singular) = NaN;
    displacement(:,e,:) = permute(x,[3 2 1]);
    for c = 1:nComp
        sigma(:,e,c) = sqrt(squeeze(covariance(c,c,:)));
    end
    if nComp == 2
        % What 1 mm of real north motion becomes, with this epoch's weights.
        leak = pagemldivide(N,pagemtimes(Aw,'transpose',northColumn,'none'));
        leak(:,:,singular) = NaN;
        leakage(:,e,:) = permute(leak,[3 2 1]);
    end
end
resolved = all(isfinite(displacement(:,2:end,:)),[2 3]);
displacement(resolved,1,:) = 0;
sigma(resolved,1,:) = 0;

% Velocity: slope of a linear fit over the common period.
t = days(dates - dates(1)) / 365.25;
G = [ones(nEpochs,1) t(:)];
velocity = NaN(nNodes,nComp);
for c = 1:nComp
    coefficients = G \ displacement(:,:,c)';
    velocity(:,c) = coefficients(2,:)';
end

% 2D: what 1 mm of real north motion becomes in east and up, with the
% weights of the estimate (the last epoch for the summary).
northLeakage = [];
northLeakageByEpoch = [];
if strcmp(report.mode,'2D')
    northLeakageByEpoch = leakage;
    northLeakage = squeeze(leakage(:,end,:));
    if nNodes == 1, northLeakage = northLeakage(:)'; end
end

sources = struct('label',{},'folder',{},'orbit',{},'headingDeg',{},'incidenceMeanDeg',{}, ...
    'sourceExport',{},'nodesInterpolated',{});
for k = 1:nModels
    m = models{k};
    sources(k) = struct('label',m.label,'folder',m.folder,'orbit',m.orbit, ...
        'headingDeg',m.headingDeg,'incidenceMeanDeg',mean(m.incidenceDeg,'omitnan'), ...
        'sourceExport',m.sourceExport,'nodesInterpolated',~report.nodesMatch(k));
end
result = struct('mode',report.mode,'components',{components}, ...
    'pointId',first.pointId(:),'lonlat',first.lonlat,'xy',first.xy,'dates',dates, ...
    'displacement',displacement,'std',sigma,'velocity',velocity, ...
    'northLeakage',northLeakage,'northLeakageByEpoch',northLeakageByEpoch, ...
    'amplification',report.amplification, ...
    'uncertainty',['conservative: var(d(t) - d(t0)) = s(t)^2 + s(t0)^2 per model ' ...
    '(no temporal covariance available); 0 at the first epoch'], ...
    'sources',sources,'report',report,'options',options, ...
    'grid',struct('projDim',first.projDim,'epsgCode',first.epsgCode, ...
    'gridResolution',first.gridResolution,'gridSize',first.gridSize, ...
    'gridOrigin',first.gridOrigin));
end

function [displacement,sigma] = onEpochs(model,dates)
%ONEPOCHS Model series and standard deviation interpolated to DATES.
x = datenum(model.dates(:)); xq = datenum(dates(:)); %#ok<DATNM>
displacement = interp1(x,double(model.displacement)',xq,'linear')';
sigma = interp1(x,double(model.std)',xq,'linear')';
end

function values = onNodes(xy,values,xyTarget)
%ONNODES Values at the nodes XY interpolated onto XYTARGET (linear, 2D).
out = NaN(size(xyTarget,1),size(values,2));
interpolant = scatteredInterpolant(xy(:,1),xy(:,2),zeros(size(xy,1),1),'linear','none');
for e = 1:size(values,2)
    interpolant.Values = values(:,e);
    out(:,e) = interpolant(xyTarget(:,1),xyTarget(:,2));
end
values = out;
end
