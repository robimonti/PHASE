function [corrected, applied] = correctUnwrapJumps(series, detection, groupIds)
%CORRECTUNWRAPJUMPS Remove selected unwrapping jumps from a PSI export.
%   [CORRECTED, APPLIED] = phase_stamps.correctUnwrapJumps(SERIES,
%   DETECTION, GROUPIDS) removes the jumps of the groups GROUPIDS of
%   DETECTION (from phase_stamps.detectUnwrapJumps) from SERIES:
%     - 'epoch' group: k half wavelengths are subtracted at that epoch;
%     - 'step' group: the part of the series on the other side of the
%       step from the master epoch is shifted by k half wavelengths, so
%       the master epoch stays at zero.
%   Groups with status 'deformation' are refused (likely real movement).
%
%   The velocity of each corrected PS changes by the least-squares rate of
%   its correction over the export epochs. StaMPS estimates the velocity
%   with the same design for every PS, so this matches its estimate when
%   its interferogram weights are equal (the default); the reference area
%   is not recomputed (re-reference the result if it contains corrected PS).
%
%   APPLIED is a struct array (id, type, epochIndex, timeDays, cycles,
%   pointCount, velocityChange in mm/year) describing each correction.
%
%   See also phase_stamps.detectUnwrapJumps,
%   phase_stamps.createUnwrapCorrectedExport.

corrected = series;
groups = detection.groups;
h = detection.halfWavelengthMm;
timeDays = series.timeDays(:)';
nEpochs = numel(timeDays);
masterIndex = find(all(series.displacement == 0 | ~isfinite(series.displacement),1),1);
applied = struct('id',{},'type',{},'epochIndex',{},'timeDays',{},'cycles',{}, ...
    'pointCount',{},'velocityChange',{});
design = [ones(nEpochs,1) timeDays(:)/365.25];

for id = unique(groupIds(:))'
    match = find([groups.id] == id,1);
    if isempty(match)
        error('PHASE:UnwrapGroup','Unknown unwrapping group %d.',id);
    end
    group = groups(match);
    if strcmp(group.status,'deformation')
        error('PHASE:UnwrapGroup', ...
            'Group %d fades out like a real movement and is not corrected.',id);
    end
    correction = zeros(1,nEpochs);
    shift = group.cycles * h;
    if strcmp(group.type,'epoch')
        correction(group.epochIndex) = -shift;
    elseif ~isempty(masterIndex) && masterIndex < group.epochIndex
        correction(group.epochIndex:end) = -shift;
    else
        correction(1:group.epochIndex-1) = shift;
    end
    rate = design \ correction(:);
    points = group.pointIndices;
    corrected.displacement(points,:) = corrected.displacement(points,:) + correction;
    corrected.velocity(points) = corrected.velocity(points) + rate(2);
    applied(end+1) = struct('id',id,'type',group.type,'epochIndex',group.epochIndex, ...
        'timeDays',group.timeDays,'cycles',group.cycles, ...
        'pointCount',group.pointCount,'velocityChange',rate(2)); %#ok<AGROW>
end
end
