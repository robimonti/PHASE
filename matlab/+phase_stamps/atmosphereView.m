function data = atmosphereView(report,layer,epoch,point)
%ATMOSPHEREVIEW Map, series and metrics of an atmospheric report for the page.
%   DATA = phase_stamps.atmosphereView(REPORT, LAYER, EPOCH, POINT) returns
%   what the Atmospheric correction page shows for acquisition EPOCH and
%   PS POINT (indices, clamped to the valid range). LAYER selects the map
%   values [mm]:
%     'before'   - displacement without correction;
%     'after'    - displacement with correction;
%     'removed'  - component subtracted by the export;
%     'pipeline' - before - after (also includes unwrapping/SCLA changes
%                  when "before" is the independent correction-off branch).
%   DATA.points holds [lon lat value index] for at most 30000 PS (display
%   only: every PS enters the metrics); DATA.limit is the colour limit
%   (98th percentile). The other fields are copied from REPORT (see
%   phase_stamps.assessAtmosphere and phase_stamps.compareAtmosphere).
%
%   See also phase_stamps.compareAtmosphere.

if nargin < 2, layer = 'before'; end
if nargin < 3, epoch = 1; end
if nargin < 4, point = 1; end
epoch = max(1,min(numel(report.days),round(double(epoch))));
point = max(1,min(size(report.before,1),round(double(point))));
after = report.corrected.displacement;
switch layer
    case 'before'
        values = report.before(:,epoch);
    case 'after'
        values = after(:,epoch);
    case 'removed'
        values = report.removed(:,epoch);
    case 'pipeline'
        values = report.before(:,epoch) - after(:,epoch);
    otherwise
        error('PHASE:AtmosphereLayer','Unknown atmospheric map layer.');
end

% PS drawn on the map: evenly thinned to 30000.
idx = find(all(isfinite(report.corrected.lonlat),2));
if numel(idx) > 30000
    idx = idx(round(linspace(1,numel(idx),30000)));
end

% Colour limit: the same for before/after (so they can be compared), its
% own for the difference layers.
limit = percentileLimit([report.before(:,epoch); after(:,epoch)]);
if any(strcmp(layer,{'removed','pipeline'}))
    limit = percentileLimit(values);
end

data = struct('ok',true,'points',[report.corrected.lonlat(idx,:) values(idx) idx], ...
    'limit',limit,'epoch',epoch,'dates',{cellstr(datestr(report.days,'yyyy-mm-dd'))}, ...
    'status',report.status,'method',report.cfg.tropo_method,'comparisonKind',report.comparisonKind, ...
    'independentBranch',report.independentBranch,'metrics',report.metrics, ...
    'counts',report.evaluationCounts,'warnings',{report.warnings}, ...
    'point',point,'lonlat',report.corrected.lonlat(point,:), ...
    'timeDays',report.days - report.days(1),'before',report.before(point,:), ...
    'after',after(point,:),'removed',report.removed(point,:), ...
    'velocityChange',report.changes(point,1),'annualAmplitudeChange',report.changes(point,2));
end

function limit = percentileLimit(values)
%PERCENTILELIMIT 98th percentile of |VALUES| (finite only), at least 1 mm.
z = sort(abs(values(isfinite(values))));
limit = 1;
if ~isempty(z)
    limit = max(1,z(max(1,round(0.98*numel(z)))));
end
end
