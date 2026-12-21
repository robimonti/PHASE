function state = cacheNativeCross(state)
%CACHENATIVECROSS Reuse separable native STC kernels across Combine nodes.
%   Cache only the small time and location tables. The full cross
%   covariance is still built only for the support of an operator.
if ~strcmp(state.kind,'nativeSTC') || isfield(state,'whitenedTargets')
    return
end
[targetTime,~,targetTimeIndex] = unique(state.coordinates(:,1));
[obsTime,~,obsTimeIndex] = unique(state.observations(:,1));
[targetXY,~,targetXYIndex] = unique(state.coordinates(:,2:end),'rows');
[obsXY,~,obsXYIndex] = unique(state.observations(:,2:end),'rows');
entries = numel(targetTime)*numel(obsTime) + size(targetXY,1)*size(obsXY,1);
if 8 * entries > 16 * 1024^2
    return
end
timeLag = abs(targetTime-obsTime');
if size(targetXY,2) == 1
    spaceLag = abs(targetXY-obsXY');
else
    spaceLag = hypot(targetXY(:,1)-obsXY(:,1)',targetXY(:,2)-obsXY(:,2)');
end
state.crossKernel = struct( ...
    'time',state.timeFunction(state.timeParameters,timeLag), ...
    'space',state.spaceFunction(state.spaceParameters,spaceLag), ...
    'targetTime',targetTimeIndex,'obsTime',obsTimeIndex, ...
    'targetSpace',targetXYIndex,'obsSpace',obsXYIndex);
end
