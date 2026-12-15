function changed = repairTrainCompatibility(root)
%REPAIRTRAINCOMPATIBILITY Fix the stable-area selection of TRAIN aps_linear.
%   CHANGED = phase_stamps.repairTrainCompatibility(ROOT) patches
%   ROOT/matlab/aps_linear.m of the TRAIN copy installed with PHASE and
%   returns true when the file was changed (false when already fixed).
%
%   TRAIN (pinned commit) builds the list of PS to exclude from the
%   phase/height fit as
%       ixnon_points = ixnon_points(ix_points);
%   which keeps the PS INSIDE the stable polygon in the exclusion list, so
%   the fit used the PS outside it. The line becomes
%       ixnon_points = setdiff(ixnon_points,ix_points);
%   A guard is also added before the fit: it drops PS with non-finite
%   height or phase and stops with PHASE:AtmosphereEstimation when fewer
%   than 10 PS or no height diversity are left. The estimator itself
%   (TRAIN's least-squares phase/height model) is unchanged.
%
%   The original file is kept once as aps_linear.m.phase-original. Errors
%   with PHASE:TrainCompatibility when the expected TRAIN code is not found.
%
%   See also phase_stamps.prepareRuntime, phase_stamps.prepareAtmosphere.

file = fullfile(root,'matlab','aps_linear.m');
source = fileread(file);
fixed = source;

% 1 - Inverted exclusion list.
anchor = 'ixnon_points=ixnon_points(ix_points);';
if contains(source,anchor)
    fixed = strrep(fixed,anchor, ...
        'ixnon_points=setdiff(ixnon_points,ix_points); % PHASE: exclude only points outside the stable area');
end

% 2 - Guard before the design matrix of the fit.
anchor = '    A = [hgt(ix_points) ones([length(ix_points) 1])];';
marker = '% PHASE: require a finite, identifiable stable-area fit';
if ~contains(source,marker)
    guard = strjoin({ ...
        ['    ' marker], ...
        '    ix_points=ix_points(isfinite(hgt(ix_points)) & isfinite(phuw(ix_points,k)));', ...
        '    if numel(ix_points)<10 || range(hgt(ix_points))<=eps(max(abs(hgt(ix_points))))', ...
        '        error(''PHASE:AtmosphereEstimation'',''Too few finite PS or no height diversity in the estimation area for interferogram %d.'',k);', ...
        '    end'},newline);
    if ~contains(fixed,anchor)
        error('PHASE:TrainCompatibility', ...
            'Cannot verify the TRAIN linear stable-area estimator. Use the supported TRAIN runtime.');
    end
    fixed = strrep(fixed,anchor,[guard newline anchor]);
end

changed = ~strcmp(source,fixed);
if ~changed, return; end
backup = [file '.phase-original'];
if ~isfile(backup), copyfile(file,backup); end
fid = fopen(file,'w');
if fid < 0
    error('PHASE:TrainWrite','Cannot apply the TRAIN stable-area fix: %s',file);
end
clean = onCleanup(@()fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',fixed);
clear aps_linear   % reload the patched function
end
