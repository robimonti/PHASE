function results = benchmark_temporal_synthetic(outDir, varargin)
%BENCHMARK_TEMPORAL_SYNTHETIC Synthetic benchmark of the PHASE temporal pathway.
%
%   results = benchmark_temporal_synthetic(outDir)
%   results = benchmark_temporal_synthetic(outDir, 'nRealizations', 50, ...)
%
% Three scenarios with known displacement are sampled on a Sentinel-1
% acquisition calendar and corrupted by Gaussian noise:
%   'settlement' - stable target with a sudden settlement midway through the
%                  period, followed by stabilization (e.g. a bridge joint);
%   'seasonal'   - stationary cyclic thermal behavior with annual and
%                  semi-annual components, i.e. periodic but not a pure
%                  sinusoid (e.g. a dam crest);
%   'seasonalVariable' - the same cycle with a year-to-year amplitude
%                  modulation (warmer and colder years) superimposed on a
%                  decelerating settlement (e.g. a dam crest under
%                  consolidation), i.e. neither stationary nor linear.
% Each realization is modeled with:
%   - a constant-velocity linear model,
%   - a linear model with an annual harmonic (EGMS-like velocity and
%     seasonality attributes),
%   - the PHASE temporal pathway (ModellingInTime, automatic settings).
% Errors are computed against the synthetic truth, with all series referenced
% to the first epoch as in the PHASE exports. The RMS error over the epochs is
% computed per realization, then summarized over the realizations. The formal
% PHASE uncertainty is checked by the percentage of epochs whose error lies
% within +-2 sigma (about 95% if the uncertainty is realistic).
%
% Name-value options (defaults in brackets):
%   'nRealizations' [50]     noise realizations per scenario
%   'sigma'         [1.5]    noise standard deviation [mm]
%   'seed'          [42]     random seed
%   'startDate'     [2019-01-03]   first acquisition
%   'endDate'       [2023-01-01]   last acquisition
%   'revisit'       [12]     revisit time [days]
%   'masterIndex'   []       master epoch (default: middle acquisition)
%   'splineMethod'  ['MDL']  automatic spline selection criterion
%   'scenarios'     [{'settlement','seasonal','seasonalVariable'}]
%
% Outputs (in outDir): benchmark_temporal_rms.csv, benchmark_temporal_summary.csv,
% benchmark_temporal_<scenario>.png/.fig (one realization), and results.mat.
%
% Run from any folder; the PHASE root is located from this file.

p = inputParser;
addRequired(p, 'outDir', @(x) ischar(x) || isstring(x));
addParameter(p, 'nRealizations', 50, @(x) isscalar(x) && x >= 1);
addParameter(p, 'sigma', 1.5, @(x) isscalar(x) && x > 0);
addParameter(p, 'seed', 42, @isscalar);
addParameter(p, 'startDate', datetime(2019,1,3), @(x) isdatetime(x));
addParameter(p, 'endDate', datetime(2023,1,1), @(x) isdatetime(x));
addParameter(p, 'revisit', 12, @(x) isscalar(x) && x > 0);
addParameter(p, 'masterIndex', [], @(x) isempty(x) || isscalar(x));
addParameter(p, 'splineMethod', 'MDL', @ischar);
addParameter(p, 'scenarios', {'settlement', 'seasonal', 'seasonalVariable'}, @iscellstr);
parse(p, outDir, varargin{:});
o = p.Results;
outDir = char(o.outDir);
if ~isfolder(outDir), mkdir(outDir); end

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
oldDir = pwd; cd(root); restoreDir = onCleanup(@() cd(oldDir));
addpath(root, fullfile(root, 'MatlabFunctions'));

% Acquisition calendar and master epoch
dates = (o.startDate:days(o.revisit):o.endDate)';
t = days(dates - dates(1));                 % [days] from the first epoch
nt = numel(t);
master = o.masterIndex;
if isempty(master), master = round(nt/2); end

scenarios = o.scenarios;
yr = 365.25;
truthFcn = struct( ...
    'settlement', @(tt) -12 ./ (1 + exp(-(tt - tt(end)/2) / 15)), ...
    'seasonal',   @(tt) 4*sin(2*pi*tt/yr) + 1.5*sin(4*pi*tt/yr + 0.8), ...
    'seasonalVariable', @(tt) 4*(1 + 0.35*sin(2*pi*tt/(2.7*yr) + 1)).*sin(2*pi*tt/yr) ...
        + 1.5*sin(4*pi*tt/yr + 0.8) - 4*(1 - exp(-tt/400)));

rng(o.seed);
work = fullfile(outDir, 'work'); if ~isfolder(work), mkdir(work); end
figs = fullfile(work, 'figs'); if ~isfolder(figs), mkdir(figs); end
detectedOS = detectOS();

rows = {};
example = struct();
for sc = 1:numel(scenarios)
    name = scenarios{sc};
    truth = truthFcn.(name)(t);
    truth_m = truth - truth(master);          % PSI series are relative to the master
    nR = o.nRealizations;
    obs = repmat(truth_m', nR, 1) + o.sigma * randn(nR, nt);
    obs(:, master) = 0;                       % zero at the master by construction

    % --- PHASE temporal pathway (all realizations in one call)
    xy = [500000 + (1:nR)' * 10, 4980000 * ones(nR, 1)];
    ids = (1:nR)';
    vel = zeros(nR, 1);
    dataIN = [ids, xy, vel, obs];
    opts = {'spline_method', o.splineMethod};
    % ModellingInTime expects row vectors of dates and times (as in Module 2)
    [~, ~, ~, ~, obs_p5] = ModellingInTime(detectedOS, work, figs, dataIN, obs, ids, ...
        dates', t', xy, 'auto', 'auto', 'auto', 'filtering', opts);

    for r = 1:nR
        y = obs(r, :)';

        % Linear model
        A_lin = [ones(nt,1), t];
        m_lin = A_lin * (A_lin \ y);
        % Linear + annual harmonic
        A_ann = [A_lin, cos(2*pi*t/365.25), sin(2*pi*t/365.25)];
        m_ann = A_ann * (A_ann \ y);
        % PHASE (referenced to its first output epoch)
        tp = obs_p5{r, 1}(:);
        mp = obs_p5{r, 6}(1, :)';
        m_phase = interp1(tp, mp, t, 'linear', NaN);

        % Common reference: first epoch where every model is defined
        % (normally the first acquisition)
        k = find(~isnan(m_phase), 1);
        truth1 = truth - truth(k);
        e_lin = (m_lin - m_lin(k)) - truth1;
        e_ann = (m_ann - m_ann(k)) - truth1;
        e_pha = (m_phase - m_phase(k)) - truth1;
        % Calibration of the formal uncertainty (referenced to the same epoch)
        s_pha = interp1(tp, obs_p5{r, 6}(2, :)', t, 'linear', NaN);
        use = ~isnan(e_pha) & ~isnan(s_pha) & s_pha > 0;
        cov2 = 100 * mean(abs(e_pha(use)) <= 2 * s_pha(use));
        rows(end+1, :) = {name, r, rmsOmit(e_lin), rmsOmit(e_ann), rmsOmit(e_pha), ...
            rmsOmit(s_pha(use)), cov2}; %#ok<AGROW>

        if r == 1
            example.(name) = struct('t', t, 'dates', dates, 'obs', y - y(k), 'truth', truth1, ...
                'linear', m_lin - m_lin(k), 'linearAnnual', m_ann - m_ann(k), 'phase', m_phase - m_phase(k), ...
                'phaseStd', interp1(tp, obs_p5{r, 6}(2, :)', t, 'linear', NaN));
        end
    end
end

T = cell2table(rows, 'VariableNames', {'scenario', 'realization', 'rms_linear_mm', 'rms_linear_annual_mm', ...
    'rms_phase_mm', 'rms_sigma_phase_mm', 'coverage_2sigma_pct'});
writetable(T, fullfile(outDir, 'benchmark_temporal_rms.csv'));
S = groupsummary(T, 'scenario', {'mean', 'std'}, {'rms_linear_mm', 'rms_linear_annual_mm', 'rms_phase_mm', ...
    'rms_sigma_phase_mm', 'coverage_2sigma_pct'});
writetable(S, fullfile(outDir, 'benchmark_temporal_summary.csv'));
disp(S);

% Figures (first realization of each scenario)
for sc = 1:numel(scenarios)
    name = scenarios{sc};
    ex = example.(name);
    f = figure('Visible', 'off', 'Position', [100 100 1100 450]);
    hold on; grid on; box on;
    ok = ~isnan(ex.phase) & ~isnan(ex.phaseStd);
    fill([ex.dates(ok); flipud(ex.dates(ok))], [ex.phase(ok) + ex.phaseStd(ok); flipud(ex.phase(ok) - ex.phaseStd(ok))], ...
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
