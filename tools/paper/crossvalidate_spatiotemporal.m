function results = crossvalidate_spatiotemporal(inputsFile, outDir, varargin)
%CROSSVALIDATE_SPATIOTEMPORAL Spatial cross-validation of the PHASE spatio-temporal engines.
%
%   results = crossvalidate_spatiotemporal(inputsFile, outDir)
%   results = crossvalidate_spatiotemporal(inputsFile, outDir, 'scheme', 'block', 'blockLength', 600)
%
% inputsFile is the files/modelInputs.mat written by PHASE Module 2 when an
% automatic spatio-temporal model (DET or STC, 1D or 2D) is run. The same
% engine and settings are re-run with some PS withheld; the field is
% predicted at the withheld locations and compared with their observations.
%
% Schemes ('scheme'):
%   'loo'   - leave-one-out: each PS is withheld in turn (one run per PS);
%   'kfold' - PS split at random into 'k' groups (one run per group);
%   'block' - contiguous blocks along the centerline (1D, 'blockLength' in m)
%             or square blocks (2D, side 'blockLength' in m), to reproduce
%             data gaps such as tunnels.
%
% For a withheld PS observed at epoch t, with the series referenced to the
% first epoch t1 as in the PHASE exports:
%   e(t) = [d(t) - d(t1)] - dhat(t),
%   z(t) = e(t) / sqrt( sigmahat(t)^2 + 2 sigma_nu^2 ),     t ~= t1,
% where dhat is the prediction at the PS location (query points), sigmahat
% the formal standard deviation at the nearest output-grid node, and
% sigma_nu^2 the noise variance estimated by the engine (both d(t) and
% d(t1) carry noise). If the formal uncertainty is realistic, z has about
% zero mean and unit standard deviation.
%
% Name-value options (defaults in brackets):
%   'scheme'      ['loo']   'loo' | 'kfold' | 'block'
%   'k'           [10]      groups for 'kfold'
%   'blockLength' [500]     block size [m] for 'block'
%   'maxFolds'    [Inf]     run at most this many folds (quick checks)
%   'seed'        [1]       random seed for 'kfold'
%   'engine'      ['']      override the engine, e.g. 'DET1D' (default: the
%                           one stored in inputsFile)
%
% Outputs (in outDir): crossvalidation_samples.csv (one row per withheld
% observation), crossvalidation_summary.csv and results.mat.

p = inputParser;
addRequired(p, 'inputsFile', @(x) ischar(x) || isstring(x));
addRequired(p, 'outDir', @(x) ischar(x) || isstring(x));
addParameter(p, 'scheme', 'loo', @(x) ismember(x, {'loo', 'kfold', 'block'}));
addParameter(p, 'k', 10, @(x) isscalar(x) && x >= 2);
addParameter(p, 'blockLength', 500, @(x) isscalar(x) && x > 0);
addParameter(p, 'maxFolds', Inf, @(x) isscalar(x) && x >= 1);
addParameter(p, 'seed', 1, @isscalar);
addParameter(p, 'engine', '', @ischar);
parse(p, inputsFile, outDir, varargin{:});
o = p.Results;
outDir = char(o.outDir);
if ~isfolder(outDir), mkdir(outDir); end

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
oldDir = pwd; cd(root); restoreDir = onCleanup(@() cd(oldDir));
addpath(root, fullfile(root, 'MatlabFunctions'));

L = load(char(o.inputsFile));
S = L.modelInputs;
engine = o.engine;
if isempty(engine)
    family = strrep(S.procType, 'spatial', '');
    engine = [family S.projDim];
end
is1D = endsWith(engine, '1D');
nPS = size(S.displIN_AOI, 1);

% --- Folds
switch o.scheme
    case 'loo'
        folds = num2cell((1:nPS)');
    case 'kfold'
        rng(o.seed);
        g = mod(randperm(nPS) - 1, o.k) + 1;
        folds = arrayfun(@(j) find(g == j)', (1:o.k)', 'UniformOutput', false);
    case 'block'
        if is1D
            sPS = S.centerline_data.projected_distances(:);
            b = floor((sPS - min(sPS)) / o.blockLength);
        else
            xy0 = S.xyIN_AOI - min(S.xyIN_AOI, [], 1);
            b = floor(xy0(:,1) / o.blockLength) * 1e6 + floor(xy0(:,2) / o.blockLength);
        end
        [~, ~, g] = unique(b);
        folds = arrayfun(@(j) find(g == j)', (1:max(g))', 'UniformOutput', false);
end
folds = folds(1:min(numel(folds), o.maxFolds));
fprintf('Cross-validation of %s: %s scheme, %d folds, %d PS.\n', engine, o.scheme, numel(folds), nPS);

samples = {};
for f = 1:numel(folds)
    out = folds{f}(:);
    keep = setdiff((1:nPS)', out);
    work = fullfile(outDir, 'work', sprintf('fold%04d', f));
    [args, figsDir] = buildArgs(engine, S, keep, S.xyIN_AOI(out, :), work);
    fprintf('\n=== Fold %d/%d: %d PS withheld ===\n', f, numel(folds), numel(out));
    [lonlatGrid, ~, t_full, ~, ~, stdGrid, displQ] = feval(['STmodel_' engine], args{:});
    stdGrid = full(stdGrid); displQ = full(displQ);

    noiseFile = fullfile(fileparts(figsDir), 'files', 'residualDiagnostics', 'noise_variance.json');
    nv = jsondecode(fileread(noiseFile));
    sigma2_nu = nv.noiseVariance;

    % Nearest output-grid node of each withheld PS (formal std)
    [latPS, lonPS] = utm2deg(S.xyIN_AOI(out,1), S.xyIN_AOI(out,2), repmat(S.utmZone, numel(out), 1));
    tObs = S.t_relIN(:) - S.t_relIN(1);
    tGrid = t_full(:) - t_full(1);
    for i = 1:numel(out)
        dLon = (lonlatGrid(:,1) - lonPS(i)) * cosd(latPS(i));
        dLat = lonlatGrid(:,2) - latPS(i);
        [dist, node] = min(dLon.^2 + dLat.^2);
        sig = interp1(tGrid, stdGrid(node, :)', tObs, 'linear', NaN);
        dhat = interp1(tGrid, displQ(i, :)', tObs, 'linear', NaN);
        d = S.displIN_AOI(out(i), :)';
        d1 = d - d(1);
        e = d1 - dhat;
        z = e ./ sqrt(sig.^2 + 2 * sigma2_nu);
        valid = (2:numel(tObs))' ;
        valid = valid(~isnan(e(valid)) & ~isnan(z(valid)));
        for v = valid'
            samples(end+1, :) = {f, S.PSidIN_AOI(out(i)), tObs(v), e(v), sig(v), sqrt(sigma2_nu), z(v), ...
                sqrt(dist) * 111320}; %#ok<AGROW>
        end
    end
end

T = cell2table(samples, 'VariableNames', {'fold', 'psId', 't_days', 'e_mm', 'sigma_hat_mm', ...
    'sigma_nu_mm', 'z', 'node_distance_m'});
writetable(T, fullfile(outDir, 'crossvalidation_samples.csv'));
summary = table(string(engine), string(o.scheme), numel(folds), height(T), ...
    sqrt(mean(T.e_mm.^2)), mean(T.z), std(T.z), 100 * mean(abs(T.z) < 2), ...
    'VariableNames', {'engine', 'scheme', 'folds', 'samples', 'rms_e_mm', 'mean_z', 'std_z', 'pct_abs_z_lt_2'});
writetable(summary, fullfile(outDir, 'crossvalidation_summary.csv'));
disp(summary);
results = struct('samples', T, 'summary', summary, 'folds', {folds}, 'options', o);
save(fullfile(outDir, 'results.mat'), 'results');
end


function [args, figsDir] = buildArgs(engine, S, keep, xyQuery, work)
% Engine arguments in the order used by PHASE Module 2 (ProcessingEngine),
% with the withheld PS removed and their locations as query points.
figsDir = fullfile(work, 'figs');
gIn = fullfile(work, 'gs', 'input'); gOut = fullfile(work, 'gs', 'output');
gJob = fullfile(work, 'gs', 'jobs'); gSyn = fullfile(work, 'gs', 'synthesis');
cellfun(@(d) mkdir(d), {figsDir, gIn, gOut, gJob, gSyn});
displ = S.displIN_AOI(keep, :);
ids = S.PSidIN_AOI(keep);
xy = S.xyIN_AOI(keep, :);
opts = S.scientificOptions;
switch engine
    case 'DET1D'
        c = S.centerline_data; c.projected_distances = c.projected_distances(keep);
        args = {displ, ids, S.t_dateIN, S.t_relIN, c, figsDir, S.minMonths, gIn, gOut, gJob, gSyn, ...
            S.detectedOS, S.varNoise_DET1D, S.varNoise_manual_DET1D, S.num_spl_method_DET1D, S.spline_method_DET1D, ...
            S.num_spl_row_manual_DET1D, S.num_spl_col_manual_DET1D, S.lambda_method_DET1D, S.lambda_manual_DET1D, ...
            S.utmZone, xy, S.step_t_ST, S.detrendMethodST, S.useInclinedMeansST, S.polyDegreeST, S.markerSize, xyQuery, opts};
    case 'DET2D'
        args = {displ, ids, S.t_dateIN, S.t_relIN, S.x_grid, S.y_grid, figsDir, S.minMonths, ...
            gIn, gOut, gJob, S.detectedOS, S.varNoise_DET2D, S.varNoise_manual_DET2D, ...
            S.num_spl_method_DET2D, S.spline_method_DET2D, S.num_spl_row_manual_DET2D, S.num_spl_col_manual_DET2D, ...
            S.num_spl_t_manual_DET2D, S.lambda_method_DET2D, S.lambda_manual_DET2D, S.utmZone, xy, S.xyAOI, ...
            S.step_t_ST, S.detrendMethodST, S.useInclinedMeansST, S.polyDegreeST, S.markerSize, xyQuery, opts};
    case 'STC1D'
        c = S.centerline_data; c.projected_distances = c.projected_distances(keep);
        args = {displ, ids, S.t_dateIN, S.t_relIN, c, figsDir, S.minMonths, ...
            gIn, gOut, gJob, S.detectedOS, S.dtCov_STC1D, S.dsCov_STC1D, S.utmZone, xy, S.step_t_ST, ...
            S.detrendMethodST, S.useInclinedMeansST, S.polyDegreeST, S.tCovModel_STC2D, S.sCovModel_STC2D, S.markerSize, xyQuery, opts};
    case 'STC2D'
        args = {displ, ids, S.t_dateIN, S.t_relIN, S.x_grid, S.y_grid, S.useInclinedMeansST, figsDir, S.minMonths, ...
            gIn, gOut, gJob, S.detectedOS, S.dtCov_STC2D, S.dsCov_STC2D, S.utmZone, xy, S.xyAOI, S.step_t_ST, ...
            S.detrendMethodST, S.polyDegreeST, S.tCovModel_STC2D, S.sCovModel_STC2D, S.markerSize, xyQuery, opts};
    otherwise
        error('Unknown engine %s.', engine);
end
end
