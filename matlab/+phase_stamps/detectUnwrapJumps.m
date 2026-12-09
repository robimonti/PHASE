function result = detectUnwrapJumps(series, halfWavelengthMm, options)
%DETECTUNWRAPJUMPS Find phase-unwrapping jumps in a PSI displacement export.
%   RESULT = phase_stamps.detectUnwrapJumps(SERIES, HALFWAVELENGTHMM)
%   looks for displacement jumps of k * HALFWAVELENGTHMM (k = +-1, +-2,
%   ...), the signature of a phase-unwrapping error of k cycles. SERIES is
%   a struct from phase_project.readSeriesExport; HALFWAVELENGTHMM is half
%   the radar wavelength in mm (about 27.7 for Sentinel-1, 15.5 for
%   COSMO-SkyMed).
%
%   Method:
%   1. For every PS, the jumps between consecutive epochs, minus the PS
%      rate (median jump per day times the interval), and their robust
%      noise (1.4826 * MAD).
%   2. A jump is a candidate when it is close to k * HALFWAVELENGTHMM
%      (within tolerance * HALFWAVELENGTHMM), with k ~= 0, and larger than
%      noiseThreshold times the PS noise. PS whose noise exceeds
%      maxNoiseFraction * HALFWAVELENGTHMM give no candidates.
%   3. Two consecutive opposite candidates (+k, -k) are an error at a
%      single epoch (an interferogram unwrapped wrongly); any other
%      candidate is a step from that epoch on (a temporal unwrapping
%      error, or a real abrupt movement). The master epoch, zero by
%      construction, is never the erroneous epoch.
%   4. Candidates with the same type, epoch and k are grouped in space
%      (PS closer than clusterRadiusM are connected). A group is kept when
%      it has at least minClusterPoints PS and they are at least
%      minSupport of the PS inside its convex outline. The other PS inside
%      the outline then join the group when their jump is closer to k
%      cycles than to zero (noisy PS that missed the threshold).
%   5. The edge of a step tells an unwrapping error from a movement: the
%      error ends abruptly, so the PS within clusterRadiusM of the group
%      jump by about 0 or k cycles; a real movement fades out with
%      intermediate jumps. The test is only meaningful when those PS are
%      quiet (edgeNoiseFactor * their median noise <= the tolerance).
%
%   Tested on synthetic scenes (PS noise 1-6 mm, Sentinel-1 and
%   COSMO-SkyMed half wavelengths): no false groups on noise alone; at
%   noise well below the tolerance, wrong epochs and abrupt steps are
%   found and fading movements are recognised; at higher noise steps are
%   reported as 'undetermined'.
%
%   RESULT = phase_stamps.detectUnwrapJumps(..., OPTIONS) sets tolerance
%   (default 0.25), noiseThreshold (3), maxNoiseFraction (1/3),
%   clusterRadiusM (200), minClusterPoints (5), minSupport (0.5),
%   maxIntermediateFraction (0.2) and edgeNoiseFactor (1.5).
%
%   RESULT fields:
%     halfWavelengthMm, options  - inputs used
%     noiseMm                    - robust noise of each PS jump (mm)
%     noisyCount                 - PS too noisy to give candidates
%     candidateCount             - candidate jumps before grouping
%     isolatedCount              - candidates not in any kept group
%     groups                     - struct array, one per kept group:
%         id, type ('epoch' or 'step'), epochIndex (the wrong epoch, or
%         the first epoch after the step), timeDays, cycles (k),
%         pointIndices, pointCount, support, edgeIntermediateFraction
%         (steps with a testable edge, else NaN), centerLonLat, radiusM,
%         and status:
%           'correct'      - single-epoch error, corrected by default
%           'confirm'      - step with an abrupt edge: correct only if
%                            the user confirms it
%           'undetermined' - step whose edge cannot be tested (noisy or
%                            isolated surroundings): correct only if the
%                            user confirms it
%           'deformation'  - step that fades out: likely a real movement,
%                            never corrected
%
%   See also phase_stamps.correctUnwrapJumps,
%   phase_stamps.createUnwrapCorrectedExport.

if nargin < 3 || isempty(options), options = struct(); end
options = withDefaults(options);
if ~(isscalar(halfWavelengthMm) && halfWavelengthMm > 0)
    error('PHASE:UnwrapWavelength','The half wavelength must be a positive number of mm.');
end
h = halfWavelengthMm;

displacement = series.displacement;
timeDays = series.timeDays(:)';
lon = series.lon(:); lat = series.lat(:);
nEpochs = numel(timeDays);
valid = isfinite(lon) & isfinite(lat) & all(isfinite(displacement),2);
if ~any(valid) || nEpochs < 3
    error('PHASE:UnwrapNoData','The export has no complete time series to check.');
end
masterIndex = find(all(displacement(valid,:) == 0,1),1);

% 1. Jumps between consecutive epochs, without the PS rate, and their noise.
jumps = diff(displacement,1,2);
interval = diff(timeDays);
rate = median(jumps ./ interval,2);
jumps = jumps - rate .* interval;
noise = 1.4826 * median(abs(jumps - median(jumps,2)),2);

% 2. Candidate jumps close to a whole number of half wavelengths.
cycles = round(jumps / h);
usable = valid & noise <= options.maxNoiseFraction * h;
candidate = cycles ~= 0 & abs(jumps - cycles * h) <= options.tolerance * h & ...
    abs(jumps) >= options.noiseThreshold * noise & usable;

% 3. Opposite consecutive candidates: error at the epoch between them.
pair = candidate(:,1:end-1) & candidate(:,2:end) & ...
    cycles(:,1:end-1) == -cycles(:,2:end);
if ~isempty(masterIndex) && masterIndex >= 2 && masterIndex <= nEpochs - 1
    pair(:,masterIndex-1) = false;
end
inPair = [pair false(size(pair,1),1)] | [false(size(pair,1),1) pair];
[epochPoint, epochJump] = find(pair);              % jump j and j+1 -> epoch j+1
[stepPoint, stepJump] = find(candidate & ~inPair);  % jump j -> step from epoch j+1
type = [repmat({'epoch'},numel(epochPoint),1); repmat({'step'},numel(stepPoint),1)];
point = [epochPoint; stepPoint];
epochIndex = [epochJump + 1; stepJump + 1];
k = [cycles(sub2ind(size(cycles),epochPoint,epochJump)); ...
    cycles(sub2ind(size(cycles),stepPoint,stepJump))];

% 4.-5. Group in space, extend each group inside its outline and classify.
origin = [mean(lon(valid)) mean(lat(valid))];
[x,y] = phase_stamps.localMetres(lon,lat,origin);
validIndex = find(valid);
groups = emptyGroups();
grouped = false(size(point));
keys = unique(table(type,epochIndex,k));
for g = 1:height(keys)
    members = find(strcmp(type,keys.type{g}) & epochIndex == keys.epochIndex(g) & k == keys.k(g));
    neighbours = rangesearch([x(point(members)) y(point(members))], ...
        [x(point(members)) y(point(members))],options.clusterRadiusM);
    for component = connectedGroups(neighbours)
        indices = point(members(component{1}));
        if numel(indices) < options.minClusterPoints, continue; end
        region = insideOutline(indices,validIndex,x,y);
        support = numel(indices) / numel(region);
        if support < options.minSupport, continue; end
        group = describeGroup(keys(g,:),timeDays);
        group.support = support;
        % PS inside the outline that missed the noise threshold join the
        % group when their jump is closer to k cycles than to zero.
        jumpIndex = group.epochIndex - 1;
        others = setdiff(region,indices);
        shift = group.cycles * h;
        joins = abs(jumps(others,jumpIndex) - shift) < abs(jumps(others,jumpIndex));
        if strcmp(group.type,'epoch')
            joins = joins & abs(jumps(others,jumpIndex+1) + shift) < abs(jumps(others,jumpIndex+1));
        end
        indices = union(indices(:),others(joins));
        group = placeGroup(group,indices,x,y,origin);
        if strcmp(group.type,'epoch')
            group.status = 'correct';
        else
            group = classifyEdge(group,indices,validIndex,usable,jumps,noise,x,y,h,options);
        end
        group.id = numel(groups) + 1;
        groups(end+1) = group; %#ok<AGROW>
        grouped(members(component{1})) = true;
    end
end

result = struct('halfWavelengthMm',h,'options',options,'noiseMm',noise, ...
    'noisyCount',nnz(valid & ~usable),'candidateCount',numel(point), ...
    'isolatedCount',nnz(~grouped),'groups',groups);
end

function options = withDefaults(options)
% Fill the options not given by the caller.
defaults = struct('tolerance',0.25,'noiseThreshold',3,'maxNoiseFraction',1/3, ...
    'clusterRadiusM',200,'minClusterPoints',5,'minSupport',0.5, ...
    'maxIntermediateFraction',0.2,'edgeNoiseFactor',1.5);
names = fieldnames(defaults);
for n = 1:numel(names)
    if ~isfield(options,names{n}) || isempty(options.(names{n}))
        options.(names{n}) = defaults.(names{n});
    end
end
end

function components = connectedGroups(neighbours)
% Connected components of the graph given by RANGESEARCH neighbour lists.
count = numel(neighbours);
source = repelem((1:count)',cellfun(@numel,neighbours));
target = [neighbours{:}]';
adjacency = sparse(source,target,true,count,count);
labels = conncomp(graph(adjacency | adjacency','omitselfloops'));
components = cell(1,max(labels));
for c = 1:max(labels)
    components{c} = find(labels == c);
end
end

function region = insideOutline(indices,validIndex,x,y)
% Valid PS inside the convex outline of a group (the group itself included).
region = indices(:);
try
    outline = convhull(x(indices),y(indices));
catch
    return % Fewer than three distinct, non-collinear PS: no outline.
end
inside = inpolygon(x(validIndex),y(validIndex), ...
    x(indices(outline)),y(indices(outline)));
region = union(region,validIndex(inside));
end

function group = describeGroup(key,timeDays)
% Type, epoch and number of cycles of a group, before its PS are known.
group = emptyGroups();
group(1).type = key.type{1};
group.epochIndex = key.epochIndex;
group.timeDays = timeDays(key.epochIndex);
group.cycles = key.k;
group.edgeIntermediateFraction = NaN;
end

function group = placeGroup(group,indices,x,y,origin)
% PS of a group, with the centre and radius of the circle drawn on the map.
earthRadius = 6371000;
cx = mean(x(indices)); cy = mean(y(indices));
group.pointIndices = indices(:)';
group.pointCount = numel(indices);
group.centerLonLat = [origin(1) + rad2deg(cx/(earthRadius*cosd(origin(2)))), ...
    origin(2) + rad2deg(cy/earthRadius)];
group.radiusM = max(hypot(x(indices) - cx, y(indices) - cy)) + 20;
end

function group = classifyEdge(group,indices,validIndex,usable,jumps,noise,x,y,h,options)
% Abrupt edge ('confirm'), fading edge ('deformation') or untestable
% ('undetermined'): looks at the jump of the PS within clusterRadiusM of
% the group. The test needs PS noise well below the tolerance.
ring = rangesearch([x(validIndex) y(validIndex)],[x(indices) y(indices)], ...
    options.clusterRadiusM);
ring = setdiff(unique(validIndex([ring{:}])),indices);
ring = ring(usable(ring));
if numel(ring) < 3 || options.edgeNoiseFactor * median(noise(ring)) > options.tolerance * h
    group.status = 'undetermined';
    return
end
edge = jumps(ring,group.epochIndex - 1);
intermediate = abs(edge) > options.tolerance*h & ...
    abs(edge - group.cycles*h) > options.tolerance*h;
group.edgeIntermediateFraction = mean(intermediate);
if group.edgeIntermediateFraction <= options.maxIntermediateFraction
    group.status = 'confirm';
else
    group.status = 'deformation';
end
end

function groups = emptyGroups()
% Empty struct array with the fields of a group.
groups = struct('id',{},'type',{},'epochIndex',{},'timeDays',{},'cycles',{}, ...
    'pointIndices',{},'pointCount',{},'support',{},'edgeIntermediateFraction',{}, ...
    'centerLonLat',{},'radiusM',{},'status',{});
end
