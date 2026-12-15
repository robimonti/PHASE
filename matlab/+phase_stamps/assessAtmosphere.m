function report = assessAtmosphere(before,after,removed,lonlat,days,height,cfg)
%ASSESSATMOSPHERE Descriptive checks of an atmospheric correction.
%   REPORT = phase_stamps.assessAtmosphere(BEFORE, AFTER, REMOVED, LONLAT,
%   DAYS, HEIGHT, CFG) compares N x M displacement series [mm] without
%   (BEFORE) and with (AFTER) the correction; REMOVED is the component
%   subtracted by the export. LONLAT is N x 2, DAYS has M dates (datenum),
%   HEIGHT has N heights [m]; CFG gives the areas (atmosphereAreas).
%
%   REPORT.metrics has one row per acquisition, computed on the PS of the
%   independent evaluation area (at least 10, else NaN):
%     1 date (datenum)
%     2 dispersion before [mm]       (1.4826 x median absolute deviation)
%     3 dispersion after [mm]
%     4 correlation with height before
%     5 correlation with height after
%     6 RMS of the removed component over all PS [mm]
%     7 RMS change on the evaluation area, after - before [mm]
%     8 slope with height before [mm/km]
%     9 slope with height after [mm/km]
%   The correlation alone can stay high when the residual is tiny; the
%   slope says how many millimetres per kilometre of height remain.
%
%   REPORT.status compares the median after/before dispersion ratio with
%   0.95 and 1.05. REPORT.changes (N x 2) holds, per PS, the change of
%   velocity [mm/year] and of annual amplitude [mm] fitted with
%   [1 t sin cos] (annual terms only with at least one year of data).
%   These are diagnostics: they do not prove that real deformation was
%   preserved, and the differences are not one-sigma uncertainties. No
%   trend is removed to improve the scores.
%
%   See also phase_stamps.compareAtmosphere, phase_stamps.atmosphereAreas.

if ~isequal(size(before),size(after),size(removed)) || size(before,1) ~= size(lonlat,1) ...
        || size(before,2) ~= numel(days)
    error('PHASE:AtmosphereShape','Atmospheric comparison arrays are not aligned.');
end
areas = phase_stamps.atmosphereAreas(cfg,lonlat,height);

% Per-acquisition metrics on the evaluation area.
n = numel(days);
rows = NaN(n,9);
counts = zeros(n,1);
for k = 1:n
    valid = areas.validation & isfinite(before(:,k)) & isfinite(after(:,k)) & isfinite(height);
    counts(k) = nnz(valid);
    rows(k,1) = days(k);
    rows(k,6) = sqrt(mean(removed(isfinite(removed(:,k)),k).^2));
    if counts(k) < 10, continue; end
    b = before(valid,k);
    a = after(valid,k);
    h = height(valid);
    rows(k,2) = 1.4826*median(abs(b - median(b)));
    rows(k,3) = 1.4826*median(abs(a - median(a)));
    rows(k,4) = correlation(b,h);
    rows(k,5) = correlation(a,h);
    rows(k,7) = sqrt(mean(a.^2)) - sqrt(mean(b.^2));
    rows(k,8) = slopePerKm(b,h);
    rows(k,9) = slopePerKm(a,h);
end

usable = counts >= 10 & (rows(:,2) > eps);
status = 'Insufficient evidence';
if any(usable)
    ratio = median(rows(usable,3)./rows(usable,2));
    if ratio < 0.95
        status = 'Lower dispersion on evaluation area';
    elseif ratio > 1.05
        status = 'Higher dispersion on evaluation area';
    else
        status = 'Similar dispersion on evaluation area';
    end
end

% Per-PS changes of velocity and annual amplitude (sensitivity only).
t = (double(days(:)) - days(1))/365.25;
G = [ones(n,1) t];
if range(t) >= 1, G = [G sin(2*pi*t) cos(2*pi*t)]; end
changes = NaN(size(before,1),2);
for p = 1:size(before,1)
    valid = isfinite(before(p,:)) & isfinite(after(p,:));
    if nnz(valid) <= size(G,2), continue; end
    coefficients = G(valid,:)\[before(p,valid)' after(p,valid)'];
    changes(p,1) = coefficients(2,2) - coefficients(2,1);
    if size(G,2) == 4
        changes(p,2) = hypot(coefficients(3,2),coefficients(4,2)) - hypot(coefficients(3,1),coefficients(4,1));
    end
end

report = struct('status',status,'metrics',rows,'evaluationCounts',counts, ...
    'areas',areas,'changes',changes,'removed',removed,'days',days, ...
    'warnings',{areas.warnings},'interpretation', ...
    ['Dispersion, height correlation and height slope are diagnostics. They do not prove ' ...
    'preservation of real deformation; method differences are not one-sigma uncertainties.']);
end

function r = correlation(a,b)
%CORRELATION Pearson correlation, NaN when either input is constant.
if std(a) == 0 || std(b) == 0
    r = NaN;
else
    c = corrcoef(a,b);
    r = c(1,2);
end
end

function s = slopePerKm(values,height)
%SLOPEPERKM Least-squares slope of VALUES [mm] against HEIGHT [m], in mm/km.
h = height - mean(height);
if ~any(h), s = NaN; return; end
s = 1000*sum(h.*(values - mean(values)))/sum(h.^2);
end
