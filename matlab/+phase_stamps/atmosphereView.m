function data=atmosphereView(report,layer,epoch,point)
%ATMOSPHEREVIEW Compact map and point series; computations use every PS.
if nargin<2,layer='before';end
if nargin<3,epoch=1;end
if nargin<4,point=1;end
epoch=max(1,min(numel(report.days),round(double(epoch))));
point=max(1,min(size(report.before,1),round(double(point))));
switch layer
    case 'before',values=report.before(:,epoch);
    case 'after',values=report.corrected.displacement(:,epoch);
    case 'removed',values=report.removed(:,epoch);
    case 'pipeline',values=report.before(:,epoch)-report.corrected.displacement(:,epoch);
    otherwise,error('PHASE:AtmosphereLayer','Unknown atmospheric map layer.');
end
idx=find(all(isfinite(report.corrected.lonlat),2));
if numel(idx)>30000,idx=idx(round(linspace(1,numel(idx),30000)));end
finite=abs([report.before(:,epoch);report.corrected.displacement(:,epoch)]);
finite=sort(finite(isfinite(finite)));limit=1;
if ~isempty(finite),limit=max(1,finite(max(1,round(.98*numel(finite)))));end
if any(strcmp(layer,{'removed','pipeline'}))
    z=sort(abs(values(isfinite(values))));if ~isempty(z),limit=max(1,z(max(1,round(.98*numel(z)))));end
end
data=struct('ok',true,'points',[report.corrected.lonlat(idx,:) values(idx) idx], ...
    'limit',limit,'epoch',epoch,'dates',{cellstr(datestr(report.days,'yyyy-mm-dd'))}, ...
    'status',report.status,'method',report.cfg.tropo_method,'comparisonKind',report.comparisonKind, ...
    'independentBranch',report.independentBranch,'metrics',report.metrics, ...
    'counts',report.evaluationCounts,'warnings',{report.warnings}, ...
    'point',point,'lonlat',report.corrected.lonlat(point,:), ...
    'timeDays',report.days-report.days(1),'before',report.before(point,:), ...
    'after',report.corrected.displacement(point,:),'removed',report.removed(point,:), ...
    'velocityChange',report.changes(point,1),'annualAmplitudeChange',report.changes(point,2));
end
