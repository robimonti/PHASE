function reproduce_benchmark(outDir)
%REPRODUCE_BENCHMARK Synthetic temporal benchmark of the PHASE paper (Section 4.2).
%
%   reproduce_benchmark(outDir)
%
% Runs the synthetic temporal benchmark with the settings of the paper
% (50 realizations, sigma = 1.5 mm, seed 42) and writes into outDir:
%   benchmark_temporal_summary.csv   RMS error table (mean and std over the
%                                    realizations) and 2-sigma coverage
%   figure_9a/b/c.png                settlement scenario
%   figure_10a/b/c.png               non-stationary seasonal scenario
% Default outDir: benchmark_results in the current folder.

if nargin < 1 || isempty(outDir)
    outDir = fullfile(pwd, 'benchmark_results');
end
outDir = char(outDir);

benchmark_temporal_synthetic(outDir);
d = dir(outDir); outDir = d(1).folder;
plot_benchmark_temporal(fullfile(outDir, 'results.mat'), outDir, ...
    'scenarios', {'settlement', 'seasonalVariable'});

fig = {'settlement', 'figure_9'; 'seasonalVariable', 'figure_10'};
panel = {'a_linear', 'a'; 'b_linear_annual', 'b'; 'c_phase', 'c'};
for i = 1:size(fig, 1)
    for k = 1:size(panel, 1)
        movefile(fullfile(outDir, sprintf('%s_%s.png', fig{i,1}, panel{k,1})), ...
            fullfile(outDir, sprintf('%s%s.png', fig{i,2}, panel{k,2})));
    end
end
fprintf('RMS table: %s\n', fullfile(outDir, 'benchmark_temporal_summary.csv'));
end
