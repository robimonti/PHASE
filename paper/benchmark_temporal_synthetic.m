function results = benchmark_temporal_synthetic(outDir, varargin)
%BENCHMARK_TEMPORAL_SYNTHETIC Synthetic benchmark of the PHASE temporal model.
%
%   results = benchmark_temporal_synthetic(outDir)
%   results = benchmark_temporal_synthetic(outDir, 'nRealizations', 50, ...)
%
% Three displacement signals are sampled on a Sentinel-1 calendar (12-day
% revisit, 2019-2022) and corrupted with white noise:
%   settlement       - stable target with a 12 mm settlement midway through
%                      the period;
%   seasonal         - annual + semi-annual thermal cycle;
%   seasonalVariable - the same cycle with the annual amplitude growing from
%                      2.5 to 7 mm midway through the period, plus a
%                      decelerating 5 mm settlement (time constant 300 days).
% Each noisy series is fitted with a constant-velocity model, a linear +
% annual model and the PHASE temporal model (ModellingInTime, automatic
% settings). All series are referenced to the first epoch, as in the PHASE
% exports, and compared with the true signal. The coverage is the share of
% epochs where |error| <= 2 sigma of the PHASE model (about 95% if sigma is
% realistic).
%
% Options (name-value, default in brackets):
%   nRealizations  [50]          noise realizations per scenario
%   sigma          [1.5]         noise standard deviation [mm]
%   seed           [42]          random seed
%   startDate      [2019-01-03]  first acquisition
%   endDate        [2023-01-01]  last acquisition
%   revisit        [12]          revisit time [days]
%   masterIndex    []            master epoch (default: middle acquisition)
%   splineMethod   ['MDL']       spline selection criterion
%   scenarios      [all three]
%   example        ['median']    realization kept for the figures: 'median'
%                                (median ratio between the PHASE and the
%                                linear + annual RMS errors) or an index
%
% Writes to outDir: benchmark_temporal_rms.csv (one row per realization),
% benchmark_temporal_summary.csv (mean and std per scenario), a quick-look
% figure per scenario and results.mat (input of plot_benchmark_temporal).

p = inputParser;
addRequired(p, 'outDir', @(x) ischar(x) || isstring(x));
addParameter(p, 'nRealizations', 50, @(x) isscalar(x) && x >= 1);
addParameter(p, 'sigma', 1.5, @(x) isscalar(x) && x > 0);
addParameter(p, 'seed', 42, @isscalar);
addParameter(p, 'startDate', datetime(2019,1,3), @isdatetime);
addParameter(p, 'endDate', datetime(2023,1,1), @isdatetime);
addParameter(p, 'revisit', 12, @(x) isscalar(x) && x > 0);
addParameter(p, 'masterIndex', [], @(x) isempty(x) || isscalar(x));
addParameter(p, 'splineMethod', 'MDL', @ischar);
addParameter(p, 'scenarios', {'settlement', 'seasonal', 'seasonalVariable'}, @iscellstr);
addParameter(p, 'example', 'median', @(x) (ischar(x) && strcmp(x, 'median')) || (isscalar(x) && x >= 1));
parse(p, outDir, varargin{:});
o = p.Results;
outDir = char(o.outDir);
if ~isfolder(outDir), mkdir(outDir); end
outDir = absPath(outDir);               % the run changes folder below

% PHASE root is the parent of paper/; geoSplinter is called relative to it
root = fileparts(fileparts(mfilename('fullpath')));
oldDir = pwd; cd(root); restoreDir = onCleanup(@() cd(oldDir));
addpath(fullfile(root, 'matlab'), fullfile(root, 'matlab', 'science'));

%% calendar and true signals
dates = (o.startDate:days(o.revisit):o.endDate)';
t = days(dates - dates(1));
nt = numel(t);
master = o.masterIndex;
if isempty(master), master = round(nt/2); end

yr = 365.25;
truthFcn = struct( ...
    'settlement', @(tt) -12 ./ (1 + exp(-(tt - tt(end)/2) / 15)), ...
    'seasonal',   @(tt) 4*sin(2*pi*tt/yr) + 1.5*sin(4*pi*tt/yr + 0.8), ...
    'seasonalVariable', @(tt) (2.5 + 4.5 ./ (1 + exp(-(tt - tt(end)/2) / 30))) .* sin(2*pi*tt/yr) ...
        + 1.5*sin(4*pi*tt/yr + 0.8) - 5*(1 - exp(-tt/300)));

rng(o.seed);
work = fullfile(outDir, 'work'); if ~isfolder(work), mkdir(work); end
figs = fullfile(work, 'figs'); if ~isfolder(figs), mkdir(figs); end
detectedOS = detectOS();

%% fit every realization
scenarios = o.scenarios;
rows = {};
example = struct();
for sc = 1:numel(scenarios)
    name = scenarios{sc};
    truth = truthFcn.(name)(t);
    truth_m = truth - truth(master);        % PSI series are relative to the master
    nR = o.nRealizations;
    obs = repmat(truth_m', nR, 1) + o.sigma * randn(nR, nt);
    obs(:, master) = 0;

    % PHASE: one call for all realizations, each one is a PS
    xy = [500000 + (1:nR)' * 10, 4980000 * ones(nR, 1)];
    ids = (1:nR)';
    dataIN = [ids, xy, zeros(nR, 1), obs];
    [~, ~, ~, ~, obs_p5] = ModellingInTime(detectedOS, work, figs, dataIN, obs, ids, ...
        dates', t', xy, 'auto', 'auto', 'auto', 'filtering', {'spline_method', o.splineMethod});

    cand = cell(nR, 1);
    errRatio = nan(nR, 1);
    for r = 1:nR
        y = obs(r, :)';

        A_lin = [ones(nt,1), t];
        m_lin = A_lin * (A_lin \ y);
        A_ann = [A_lin, cos(2*pi*t/yr), sin(2*pi*t/yr)];
        m_ann = A_ann * (A_ann \ y);
        tp = obs_p5{r, 1}(:);
        m_phase = interp1(tp, obs_p5{r, 6}(1, :)', t, 'linear', NaN);
        s_pha = interp1(tp, obs_p5{r, 6}(2, :)', t, 'linear', NaN);

        % errors w.r.t. the first epoch where all models are defined
        k = find(~isnan(m_phase), 1);
        truth1 = truth - truth(k);
        e_lin = (m_lin - m_lin(k)) - truth1;
        e_ann = (m_ann - m_ann(k)) - truth1;
        e_pha = (m_phase - m_phase(k)) - truth1;
        use = ~isnan(e_pha) & ~isnan(s_pha) & s_pha > 0;
        cov2 = 100 * mean(abs(e_pha(use)) <= 2 * s_pha(use));
        rows(end+1, :) = {name, r, rmsOmit(e_lin), rmsOmit(e_ann), rmsOmit(e_pha), ...
            rmsOmit(s_pha(use)), cov2}; %#ok<AGROW>
        errRatio(r) = rows{end, 5} / rows{end, 4};

        % for the figures the PHASE model stays zero at its first epoch;
        % data, baselines and truth are shifted by their mean offset from it
        c = mean(y - m_phase, 'omitnan');
        cand{r} = struct('realization', r, 't', t, 'dates', dates, 'obs', y - c, ...
            'truth', truth_m - c, 'linear', m_lin - c, 'linearAnnual', m_ann - c, ...
            'phase', m_phase, 'phaseStd', s_pha);
    end
    if ischar(o.example)
        [~, rEx] = min(abs(errRatio - median(errRatio, 'omitnan')));
    else
        rEx = min(o.example, nR);
    end
    example.(name) = cand{rEx};
end

%% tables
T = cell2table(rows, 'VariableNames', {'scenario', 'realization', 'rms_linear_mm', ...
    'rms_linear_annual_mm', 'rms_phase_mm', 'rms_sigma_phase_mm', 'coverage_2sigma_pct'});
writetable(T, fullfile(outDir, 'benchmark_temporal_rms.csv'));
S = groupsummary(T, 'scenario', {'mean', 'std'}, {'rms_linear_mm', 'rms_linear_annual_mm', ...
    'rms_phase_mm', 'rms_sigma_phase_mm', 'coverage_2sigma_pct'});
writetable(S, fullfile(outDir, 'benchmark_temporal_summary.csv'));
disp(S);

%% quick-look figures (paper figures: plot_benchmark_temporal)
for sc = 1:numel(scenarios)
    name = scenarios{sc};
    ex = example.(name);
    f = figure('Visible', 'off', 'Position', [100 100 1100 450]);
    hold on; grid on; box on;
    ok = ~isnan(ex.phase) & ~isnan(ex.phaseStd);
    fill([ex.dates(ok); flipud(ex.dates(ok))], ...
        [ex.phase(ok) + ex.phaseStd(ok); flipud(ex.phase(ok) - ex.phaseStd(ok))], ...
        [0.85 0.85 1], 'EdgeColor', 'none', 'DisplayName', 'PHASE \pm1\sigma');
    plot(ex.dates, ex.obs, 'k.', 'MarkerSize', 10, 'DisplayName', 'Observations');
    plot(ex.dates, ex.truth, 'k-', 'LineWidth', 1.5, 'DisplayName', 'Truth');
    plot(ex.dates, ex.linear, '--', 'LineWidth', 1.5, 'DisplayName', 'Linear');
    plot(ex.dates, ex.linearAnnual, '-.', 'LineWidth', 1.5, 'DisplayName', 'Linear + annual');
    plot(ex.dates, ex.phase, 'b-', 'LineWidth', 2, 'DisplayName', 'PHASE');
    ylabel('LOS displacement [mm]'); legend('Location', 'best');
    set(gca, 'FontSize', 13);
    exportgraphics(f, fullfile(outDir, ['benchmark_temporal_' name '.png']), 'Resolution', 300);
    savefig(f, fullfile(outDir, ['benchmark_temporal_' name '.fig']));
    close(f);
end

results = struct('table', T, 'summary', S, 'example', example, 'options', o, ...
    'dates', dates, 'master', master);
save(fullfile(outDir, 'results.mat'), 'results');
end


function r = rmsOmit(e)
r = sqrt(mean(e(~isnan(e)).^2));
end


function p = absPath(p)
d = dir(p);
p = d(1).folder;
end
