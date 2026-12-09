function plot_benchmark_temporal(resultsFile, outDir, varargin)
%PLOT_BENCHMARK_TEMPORAL Figures of the synthetic temporal benchmark.
%
%   plot_benchmark_temporal(resultsFile, outDir)
%   plot_benchmark_temporal(resultsFile, outDir, 'scenarios', {'settlement'}, 'sigmaFactor', 3)
%
% resultsFile is the results.mat written by benchmark_temporal_synthetic.
% Three panels with the same axes are written for each scenario:
%   <scenario>_a_linear.png          constant-velocity model
%   <scenario>_b_linear_annual.png   linear + annual model
%   <scenario>_c_phase.png           PHASE model with its uncertainty band
%
% Options (name-value, default in brackets):
%   scenarios    [all in resultsFile]
%   sigmaFactor  [3]         half-width of the uncertainty band, in sigma
%   showTruth    [false]     also draw the true signal (dashed)
%   yLimits      [struct()]  fixed y limits per scenario, e.g.
%                            struct('settlement', [-16 4])
%   format       ['png']     'png', 'pdf' or 'both'

p = inputParser;
addRequired(p, 'resultsFile', @(x) ischar(x) || isstring(x));
addRequired(p, 'outDir', @(x) ischar(x) || isstring(x));
addParameter(p, 'scenarios', {}, @iscellstr);
addParameter(p, 'sigmaFactor', 3, @(x) isscalar(x) && x > 0);
addParameter(p, 'showTruth', false, @islogical);
addParameter(p, 'yLimits', struct(), @isstruct);
addParameter(p, 'format', 'png', @(x) ismember(x, {'png', 'pdf', 'both'}));
parse(p, resultsFile, outDir, varargin{:});
o = p.Results;
outDir = char(o.outDir);
if ~isfolder(outDir), mkdir(outDir); end

R = load(char(o.resultsFile));
ex = R.results.example;
scenarios = o.scenarios;
if isempty(scenarios), scenarios = fieldnames(ex)'; end

col_data  = [0.5 0.5 0.5];
col_lin   = [0.85 0.32 0.09];
col_ann   = [0.494 0.184 0.556];
col_phase = [0 0.447 0.741];
col_band  = [0.301 0.745 0.933];
panels = {'a_linear', 'b_linear_annual', 'c_phase'};

for sc = 1:numel(scenarios)
    name = scenarios{sc};
    e = ex.(name);
    dates = e.dates(:);
    ok = ~isnan(e.phase) & ~isnan(e.phaseStd);
    band = o.sigmaFactor * e.phaseStd(:);

    % common limits, so that the three panels line up; extra room at the
    % bottom for the legend
    xl = [min(dates) max(dates)];
    if isfield(o.yLimits, name)
        yl = o.yLimits.(name);
    else
        v = [e.obs(:); e.truth(:); e.linear(:); e.linearAnnual(:); ...
            e.phase(ok) + band(ok); e.phase(ok) - band(ok)];
        lo = min(v); hi = max(v); rg = hi - lo;
        yl = [2*floor((lo - 0.45*rg)/2), 2*ceil((hi + 0.05*rg)/2)];
    end

    for k = 1:3
        f = figure('Position', [100, 100, 550, 450], 'Color', 'w');
        hold on; box on; grid on;
        h = gobjects(0);
        if k == 3
            h(end+1) = fill([dates(ok); flipud(dates(ok))], ...
                [e.phase(ok) + band(ok); flipud(e.phase(ok) - band(ok))], col_band, ...
                'EdgeColor', 'none', 'FaceAlpha', 0.3, ...
                'DisplayName', sprintf('Uncertainty (%g\\sigma)', o.sigmaFactor)); %#ok<AGROW>
        end
        h(end+1) = plot(dates, e.obs, 'o', 'MarkerEdgeColor', 'k', ...
            'MarkerFaceColor', col_data, 'MarkerSize', 5, 'DisplayName', 'Observations'); %#ok<AGROW>
        if o.showTruth
            h(end+1) = plot(dates, e.truth, '--k', 'LineWidth', 1.5, 'DisplayName', 'True signal'); %#ok<AGROW>
        end
        switch k
            case 1
                h(end+1) = plot(dates, e.linear, '-', 'Color', col_lin, ...
                    'LineWidth', 2.5, 'DisplayName', 'Linear model'); %#ok<AGROW>
            case 2
                h(end+1) = plot(dates, e.linearAnnual, '-', 'Color', col_ann, ...
                    'LineWidth', 2.5, 'DisplayName', 'Linear + annual model'); %#ok<AGROW>
            case 3
                h(end+1) = plot(dates(ok), e.phase(ok), '-', 'Color', col_phase, ...
                    'LineWidth', 2.5, 'DisplayName', 'PHASE model'); %#ok<AGROW>
                h = h([2:end 1]);   % band last in the legend
        end
        xlim(xl); ylim(yl); xtickangle(45);
        xlabel('Date'); ylabel('Displacement [mm]');
        legend(h, 'Location', 'SouthWest', 'NumColumns', 2);
        set(gca, 'FontSize', 14, 'LineWidth', 1);

        base = fullfile(outDir, sprintf('%s_%s', name, panels{k}));
        if ismember(o.format, {'png', 'both'})
            exportgraphics(f, [base '.png'], 'Resolution', 300);
        end
        if ismember(o.format, {'pdf', 'both'})
            exportgraphics(f, [base '.pdf'], 'ContentType', 'vector');
        end
        close(f);
    end
    fprintf('%s: figures written to %s\n', name, outDir);
end
end
