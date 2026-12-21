function [factor, diagonal, cleanup] = factorNative(state, stabilize, maxDenseBytes, progress)
%FACTORNATIVE Rebuild the native STC Cholesky factor from its exact recipe.
%   Off-diagonal entries are rounded to single as in the fitted observation
%   matrix. DIAGONAL is the actual double diagonal, including any jitter
%   chosen at model time. At read time the saved diagonal is used as-is.
%   Large factors use temporary panels to bound RAM. Keep CLEANUP alive
%   for the lifetime of the factor.
if nargin < 2, stabilize = false; end
if nargin < 3, maxDenseBytes = 512 * 1024^2; end
if nargin < 4, progress = []; end
diagonal = state.covarianceDiagonal(:);
n = numel(diagonal);
state = cacheLagKernels(state);
width = 256;
cleanup = [];
factor = [];
useDisk = 8 * double(n)^2 > maxDenseBytes;
if useDisk
    folder = tempname;
    mkdir(folder);
    cleanup = onCleanup(@() rmdir(folder,'s'));
    factor = struct('folder',folder,'size',n,'width',width);
end

jitter = 1e-6 * max(diagonal);
attempts = 1 + 10 * stabilize;
for attempt = 1:attempts
    if useDisk
        positive = factorPanels(factor,state,diagonal,progress);
    else
        % Construct columns in bounded blocks, even when L fits in memory.
        if attempt == 1
            matrix = zeros(n);
            for first = 1:width:n
                if ~isempty(progress), progress(first,n); end
                cols = first:min(first+width-1,n);
                matrix(:,cols) = observationBlock(state,diagonal,1:n,cols);
            end
        else
            matrix(1:n+1:end) = diagonal;
        end
        [factor,p] = chol(matrix,'lower');
        positive = p == 0;
    end
    if positive, return; end
    if attempt == 1 && stabilize
        warning('PHASE:CovarianceStabilized', ...
            'The native STC covariance requires diagonal stabilization.');
    end
    diagonal = diagonal + jitter;
    jitter = jitter * 10;
end
error('PHASE:CovarianceFactor', ...
    'Could not factor the native STC observation covariance.');
end

function positive = factorPanels(factor,state,diagonal,progress)
%FACTORPANELS Left-looking block Cholesky. Keep only the active panel and
%   one previous panel in memory. Persist full precision to temporary disk.
n = factor.size;
width = factor.width;
positive = false;
for first = 1:width:n
    if ~isempty(progress), progress(first,n); end
    cols = first:min(first+width-1,n);
    count = numel(cols);
    panel = observationBlock(state,diagonal,first:n,cols);
    for previous = 1:width:first-1
        previousPanel = phase_uncertainty.readFactorPanel(factor,previous);
        overlap = previousPanel(first-previous+1:end,:);
        clear previousPanel
        panel = panel - overlap * overlap(1:count,:)';
    end
    [leading,p] = chol(panel(1:count,:),'lower');
    if p ~= 0, return; end
    panel(1:count,:) = leading;
    panel(count+1:end,:) = (linsolve(leading,panel(count+1:end,:)',struct('LT',true)))';
    file = fullfile(factor.folder,sprintf('%d.bin',first));
    stream = fopen(file,'w');
    if stream < 0
        error('PHASE:CovarianceScratch','Cannot create temporary covariance panel %s.',file);
    end
    closeStream = onCleanup(@() fclose(stream));
    if fwrite(stream,panel,'double') ~= numel(panel)
        error('PHASE:CovarianceScratch','Insufficient disk space for temporary STC covariance panels.');
    end
    clear closeStream
end
positive = true;
end

function block = observationBlock(state,diagonal,rows,cols)
%OBSERVATIONBLOCK Reproduce the input to chol, including the native rounding.
if size(state.observations,2) == 3 && state.timeParameters(1) == 0
    block = zeros(numel(rows),numel(cols));
elseif isfield(state,'timeKernel')
    block = double(single((state.timeKernel(state.timeIndex(rows),state.timeIndex(cols)) .* ...
        state.spaceKernel(state.spaceIndex(rows),state.spaceIndex(cols))) ./ state.timeParameters(1)));
else
    a = state.observations(rows,:);
    b = state.observations(cols,:);
    timeLag = abs(a(:,1)-b(:,1)');
    block = double(single((state.timeFunction(state.timeParameters,timeLag) .* ...
        spaceKernel(state,a(:,2:end),b(:,2:end))) ./ state.timeParameters(1)));
end
[~,r,c] = intersect(rows,cols);
block(sub2ind(size(block),r,c)) = diagonal(rows(r));
end

function state = cacheLagKernels(state)
%CACHELAGKERNELS Many observations share an acquisition time and a PS.
%   Reuse the two separate kernel tables when they fit in a small budget.
[times,~,timeIndex] = unique(state.observations(:,1));
[locations,~,spaceIndex] = unique(state.observations(:,2:end),'rows');
if 8 * (numel(times)^2 + size(locations,1)^2) <= 16 * 1024^2
    state.timeKernel = state.timeFunction(state.timeParameters,abs(times-times'));
    state.spaceKernel = spaceKernel(state,locations,locations);
    state.timeIndex = timeIndex;
    state.spaceIndex = spaceIndex;
end
end

function covariance = spaceKernel(state,a,b)
distance = abs(a(:,1)-b(:,1)');
if size(a,2) == 2
    distance = sqrt(distance.^2 + (a(:,2)-b(:,2)').^2);
end
covariance = state.spaceFunction(state.spaceParameters,distance);
end
