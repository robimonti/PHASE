function plot_benchmark_temporal(resultsFile, outDir, varargin)
%PLOT_BENCHMARK_TEMPORAL Paper figures of the synthetic temporal benchmark.
%
%   plot_benchmark_temporal(resultsFile, outDir)
%   plot_benchmark_temporal(resultsFile, outDir, 'scenarios', {'settlement'}, 'sigmaFactor', 3)
%
% resultsFile is the results.mat written by benchmark_temporal_synthetic.
% For each scenario, three panels with the same axes are exported:
%   <scenario>_a_linear.png          constant-velocity linear model
%   <scenario>_b_linear_annual.png   linear model with an annual harmonic
%   <scenario>_c_phase.png           PHASE reconstruction with uncertainty band
% The style follows the publication figures of the previous PHASE articles
% (procedure1D_v2.m, "PUBLICATION-READY FIGURE EXPORT" section): 550x450 px
% figures, gray observation markers, orange linear fit, blue PHASE model with
% a light blue uncertainty band, font size 14, 300 dpi.
%
% Name-value options (defaults in brackets):
%   'scenarios'   [all in resultsFile]  scenarios to plot
%   'sigmaFactor' [3]       half-width of the uncertainty band in sigma
%   'showTruth'   [true]    plot the synthetic truth as a dashed black line
%   'yLimits'     [struct()] fixed limits per scenario, e.g.
%                            struct('settlement', [-16 4]); automatic otherwise
%   'format'      ['png']   'png' | 'pdf' (vector) | 'both'

p = inputParser;
addRequired(p, 'resultsFile', @(x) ischar(x) || isstring(x));
addRequired(p, 'outDir', @(x) ischar(x) || isstring(x));
addParameter(p, 'scenarios', {}, @iscellstr);
addParameter(p, 'sigmaFactor', 3, @(x) isscalar(x) && x > 0);
addParameter(p, 'showTruth', true, @islogical);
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

% Styling colors (as in the previous publications)
color_data  = [0.5 0.5 0.5];       % gray for data points
color_lin   = [0.85 0.32 0.09];    % orange for the linear fit
color_ann   = [0.494 0.184 0.556]; % purple for the linear + annual fit
color_phase = [0 0.447 0.741];     % MATLAB blue for PHASE
color_shade = [0.301 0.745 0.933]; % light blue for the uncertainty

for sc = 1:numel(scenarios)
    name = scenarios{sc};
    e = ex.(name);
    dates = e.dates(:);
    ok = ~isnan(e.phase) & ~isnan(e.phaseStd);
    band = o.sigmaFactor * e.phaseStd(:);

    % Same limits for the three panels so that they align in LaTeX
    x_limits = [min(dates) max(dates)];
    if isfield(o.yLimits, name)
        y_limits = o.yLimits.(name);
    else
        vals = [e.obs(:); e.truth(:); e.linear(:); e.linearAnnual(:); ...
            e.phase(ok) + band(ok); e.phase(ok) - band(ok)];
        lo = min(vals); hi = max(vals); rg = hi - lo;
        y_limits = [2*floor((lo - 0.45*rg)/2), 2*ceil((hi + 0.05*rg)/2)];  % room for the legend
    end

    panels = {'a_linear', 'b_linear_annual', 'c_phase'};
    for k = 1:3
        f = figure('Position', [100, 100, 550, 450], 'Color', 'w');
        hold on; box on; grid on;
        h = gobjects(0);
        if k == 3
            h(end+1) = fill([dates(ok); flipud(dates(ok))], ...
                [e.phase(ok) + band(ok); flipud(e.phase(ok) - band(ok))], color_shade, ...
                'EdgeColor', 'none', 'FaceAlpha', 0.3, ...
                'DisplayName', sprintf('Uncertainty (%g\\sigma)', o.sigmaFactor)); %#ok<AGROW>
        end
        h(end+1) = plot(dates, e.obs, 'o', 'MarkerEdgeColor', 'k', ...
            'MarkerFaceColor', color_data, 'MarkerSize', 5, 'DisplayName', 'Observations'); %#ok<AGROW>
        if o.showTruth
            h(end+1) = plot(dates, e.truth, '--k', 'LineWidth', 1.5, 'DisplayName', 'True signal'); %#ok<AGROW>
        end
        switch k
            case 1
                h(end+1) = plot(dates, e.linear, '-', 'Color', color_lin, ...
                    'LineWidth', 2.5, 'DisplayName', 'Linear model'); %#ok<AGROW>
            case 2
                h(end+1) = plot(dates, e.linearAnnual, '-', 'Color', color_ann, ...
                    'LineWidth', 2.5, 'DisplayName', 'Linear + annual model'); %#ok<AGROW>
            case 3
                h(end+1) = plot(dates(ok), e.phase(ok), '-', 'Color', color_phase, ...
                    'LineWidth', 2.5, 'DisplayName', 'PHASE model'); %#ok<AGROW>
                h = h([2:end 1]);  % band last in the legend, as before
        end
        ylim(y_limits); xlim(x_limits); xtickangle(45);
        ylabel('Displacement [mm]');
        xlabel('Date');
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
    fprintf('%s: panels written to %s\n', name, outDir);
end
end
