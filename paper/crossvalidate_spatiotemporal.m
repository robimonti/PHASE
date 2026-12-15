function results = crossvalidate_spatiotemporal(inputsFile, outDir, varargin)
%CROSSVALIDATE_SPATIOTEMPORAL Spatial cross-validation of the PHASE spatio-temporal models.
%
%   results = crossvalidate_spatiotemporal(inputsFile, outDir)
%   results = crossvalidate_spatiotemporal(inputsFile, outDir, 'scheme', 'block', 'blockLength', 500)
%
% inputsFile is the files/modelInputs.mat that Displacement Modeling saves
% after an automatic spatio-temporal run (DET or STC, 1D or 2D). The same
% model is run again with some PS withheld, and the field predicted at the
% withheld PS is compared with their observations.
%
% Schemes:
%   loo    leave-one-out, one run per PS
%   kfold  PS split at random into k groups, one run per group
%   block  contiguous blocks of blockLength metres along the centerline (1D)
%          or square cells of side blockLength (2D), to mimic gaps such as
%          tunnels
%
% For a withheld PS at epoch t, with the series referenced to the first
% epoch t1 as in the PHASE exports:
%   e(t) = [d(t) - d(t1)] - dhat(t)
%   z(t) = e(t) / sqrt(sigmahat(t)^2 + 2*sigma_nu^2),   t ~= t1
% dhat is the prediction at the PS (query point), sigmahat the formal std
% at the nearest grid node, sigma_nu^2 the noise variance estimated by the
% model (d(t) and d(t1) are both noisy).
% The paper reports the centred metrics e_c and z_c: the mean error of each
% PS over its epochs is removed, so the noise of the single reference epoch
% drops out:
%   e_c(t) = e(t) - mean_t(e),   z_c(t) = e_c(t) / sqrt(sigmahat(t)^2 + sigma_nu^2)
% With a realistic uncertainty, z_c has unit standard deviation.
%
% Options (name-value, default in brackets):
%   scheme         ['loo']   'loo', 'kfold' or 'block'
%   k              [10]      groups for kfold
%   blockLength    [500]     block size for block [m]
%   maxFolds       [Inf]     stop after this many folds (quick tests)
%   seed           [1]       random seed for kfold
%   engine         ['']      run another engine, e.g. 'DET1D' (default: the
%                            one stored in inputsFile)
%   checkpointDir  ['']      one .mat per finished fold (default outDir/folds);
%                            saved folds are skipped, so a stopped run resumes
%   keepWork       [false]   keep the model output of each fold
%
% Writes to outDir: crossvalidation_samples.csv (one row per withheld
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
addParameter(p, 'checkpointDir', '', @(x) ischar(x) || isstring(x));
addParameter(p, 'keepWork', false, @islogical);
parse(p, inputsFile, outDir, varargin{:});
o = p.Results;
outDir = char(o.outDir);
if ~isfolder(outDir), mkdir(outDir); end
outDir = absPath(outDir);               % the run changes folder below
ckDir = char(o.checkpointDir);
if isempty(ckDir), ckDir = fullfile(outDir, 'folds'); end
if ~isfolder(ckDir), mkdir(ckDir); end

% PHASE root is the parent of paper/; geoSplinter is called relative to it
root = fileparts(fileparts(mfilename('fullpath')));
oldDir = pwd; cd(root); restoreDir = onCleanup(@() cd(oldDir));
addpath(fullfile(root, 'matlab'), fullfile(root, 'matlab', 'science'));

L = load(char(o.inputsFile));
S = L.modelInputs;
engine = o.engine;
if isempty(engine)
    engine = [strrep(S.procType, 'spatial', '') S.projDim];
end
is1D = endsWith(engine, '1D');
nPS = size(S.displIN_AOI, 1);

%% folds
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
fprintf('Cross-validation of %s: %s, %d folds, %d PS.\n', engine, o.scheme, numel(folds), nPS);

%% run the folds
checkpointSignature = crossvalidationSignature(inputsFile, engine, o, root);
samples = {};
for f = 1:numel(folds)
    out = folds{f}(:);
    ckFile = fullfile(ckDir, sprintf('fold%04d.mat', f));
    if isfile(ckFile)
        C = load(ckFile, 'foldSamples', 'foldOut', 'checkpointSignature');
        if crossvalidationCheckpointMatches(C,checkpointSignature,out)
            samples = [samples; C.foldSamples]; %#ok<AGROW>
            fprintf('Fold %d/%d: loaded from %s\n', f, numel(folds), ckFile);
            continue
        end
    end
    keep = setdiff((1:nPS)', out);
    work = fullfile(outDir, 'work', sprintf('fold%04d', f));
    [args, figsDir] = engineArgs(engine, S, keep, S.xyIN_AOI(out, :), work);
    fprintf('Fold %d/%d: %d PS withheld\n', f, numel(folds), numel(out));
    nBefore = size(samples, 1);
    [lonlatGrid, ~, t_full, ~, ~, stdGrid, displQ] = feval(['STmodel_' engine], args{:});
    stdGrid = full(stdGrid); displQ = full(displQ);

    nv = jsondecode(fileread(fullfile(fileparts(figsDir), 'files', ...
        'residualDiagnostics', 'noise_variance.json')));
    sigma2_nu = nv.noiseVariance;

    [latPS, lonPS] = utm2deg(S.xyIN_AOI(out,1), S.xyIN_AOI(out,2), repmat(S.utmZone, numel(out), 1));
    tObs = S.t_relIN(:) - S.t_relIN(1);
    tGrid = t_full(:) - t_full(1);
    for i = 1:numel(out)
        % formal std from the nearest grid node
        dLon = (lonlatGrid(:,1) - lonPS(i)) * cosd(latPS(i));
        dLat = lonlatGrid(:,2) - latPS(i);
        [dist, node] = min(dLon.^2 + dLat.^2);
        sig = interp1(tGrid, stdGrid(node, :)', tObs, 'linear', NaN);
        dhat = interp1(tGrid, displQ(i, :)', tObs, 'linear', NaN);
        d = S.displIN_AOI(out(i), :)';
        e = (d - d(1)) - dhat;
        z = e ./ sqrt(sig.^2 + 2 * sigma2_nu);
        valid = (2:numel(tObs))';
        valid = valid(~isnan(e(valid)) & ~isnan(z(valid)));
        for v = valid'
            samples(end+1, :) = {f, S.PSidIN_AOI(out(i)), tObs(v), e(v), sig(v), ...
                sqrt(sigma2_nu), z(v), sqrt(dist) * 111320}; %#ok<AGROW>
        end
    end

    foldSamples = samples(nBefore+1:end, :); foldOut = out; %#ok<NASGU>
    save(ckFile, 'foldSamples', 'foldOut', 'checkpointSignature');
    close all force
    if ~o.keepWork
        try, rmdir(work, 's'); catch, end
    end
end

%% statistics
T = cell2table(samples, 'VariableNames', {'fold', 'psId', 't_days', 'e_mm', 'sigma_hat_mm', ...
    'sigma_nu_mm', 'z', 'node_distance_m'});
g = findgroups(T.psId);
c = splitapply(@mean, T.e_mm, g);
T.e_c_mm = T.e_mm - c(g);
T.z_c = T.e_c_mm ./ sqrt(T.sigma_hat_mm.^2 + T.sigma_nu_mm.^2);
writetable(T, fullfile(outDir, 'crossvalidation_samples.csv'));
summary = table(string(engine), string(o.scheme), numel(folds), height(T), ...
    sqrt(mean(T.e_mm.^2)), mean(T.z), std(T.z), 100 * mean(abs(T.z) < 2), ...
    sqrt(mean(T.e_c_mm.^2)), std(T.z_c), 100 * mean(abs(T.z_c) < 2), ...
    'VariableNames', {'engine', 'scheme', 'folds', 'samples', 'rms_e_mm', 'mean_z', 'std_z', ...
    'pct_abs_z_lt_2', 'rms_e_c_mm', 'std_z_c', 'pct_abs_z_c_lt_2'});
writetable(summary, fullfile(outDir, 'crossvalidation_summary.csv'));
disp(summary);
results = struct('samples', T, 'summary', summary, 'folds', {folds}, 'options', o, 'checkpointSignature', checkpointSignature);
save(fullfile(outDir, 'results.mat'), 'results');
end


function [args, figsDir] = engineArgs(engine, S, keep, xyQuery, work)
% Arguments of STmodel_<engine>, in the order used by Displacement Modeling,
% without the withheld PS and with their positions as query points.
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
        [timeModel,spaceModel]=covarianceModels1D(S);
        args = {displ, ids, S.t_dateIN, S.t_relIN, c, figsDir, S.minMonths, ...
            gIn, gOut, gJob, S.detectedOS, S.dtCov_STC1D, S.dsCov_STC1D, S.utmZone, xy, S.step_t_ST, ...
            S.detrendMethodST, S.useInclinedMeansST, S.polyDegreeST, timeModel, spaceModel, ...
            S.markerSize, xyQuery, opts};
    case 'STC2D'
        args = {displ, ids, S.t_dateIN, S.t_relIN, S.x_grid, S.y_grid, S.useInclinedMeansST, figsDir, S.minMonths, ...
            gIn, gOut, gJob, S.detectedOS, S.dtCov_STC2D, S.dsCov_STC2D, S.utmZone, xy, S.xyAOI, S.step_t_ST, ...
            S.detrendMethodST, S.polyDegreeST, S.tCovModel_STC2D, S.sCovModel_STC2D, S.markerSize, xyQuery, opts};
    otherwise
        error('Unknown engine %s.', engine);
end
end


function p = absPath(p)
d = dir(p);
p = d(1).folder;
end

function [timeModel,spaceModel]=covarianceModels1D(S)
% Old captures contain only the 2D fields actually used by those releases.
if isfield(S,'tCovModel_STC1D') && isfield(S,'sCovModel_STC1D')
    timeModel=S.tCovModel_STC1D;spaceModel=S.sCovModel_STC1D;
else
    warning('PHASE:LegacyModelInputs','Old capture: reproducing its recorded 2D covariance choices for STC1D.');
    timeModel=S.tCovModel_STC2D;spaceModel=S.sCovModel_STC2D;
end
end
