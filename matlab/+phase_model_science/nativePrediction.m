function values = nativePrediction(target,obs,weights,timeFunction,timeParameters,spaceFunction,spaceParameters)
%NATIVEPREDICTION Evaluate a native STC prediction with bounded kernel buffers.
%   MATLAB evaluates the original mixed double-covariance/single-weights
%   product in the weight precision. Fill that same matrix in blocks and
%   keep the original GEMV dimensions and observation order. Changing the
%   GEMV row count can amplify single-precision cancellation in the result.
nObs = size(obs,1);
cross = zeros(size(target,1),nObs,'like',weights);
batch = max(1,floor(192 * 1024^2 / (8 * 8 * nObs)));
for first = 1:batch:size(target,1)
    rows = first:min(first+batch-1,size(target,1));
    timeLag = abs(target(rows,1)-obs(:,1)');
    spaceLag = abs(target(rows,2)-obs(:,2)');
    if size(target,2) == 3
        spaceLag = sqrt(spaceLag.^2 + (target(rows,3)-obs(:,3)').^2);
    end
    cross(rows,:) = (timeFunction(timeParameters,timeLag) .* ...
        spaceFunction(spaceParameters,spaceLag)) ./ timeParameters(1);
end
values = cross * weights;
end
