function changed=repairTrainCompatibility(root)
%REPAIRTRAINCOMPATIBILITY Fix the inverted stable-area mask in pinned TRAIN.
% The estimator remains TRAIN's original least-squares phase/height model.
% Its non-deforming PS must be included, not placed in the exclusion list.
file=fullfile(root,'matlab','aps_linear.m');source=fileread(file);fixed=source;
anchor='ixnon_points=ixnon_points(ix_points);';
if contains(source,anchor)
    fixed=strrep(fixed,anchor, ...
        'ixnon_points=setdiff(ixnon_points,ix_points); % PHASE: exclude only points outside the stable area');
end
anchor='    A = [hgt(ix_points) ones([length(ix_points) 1])];';
if ~contains(source,'% PHASE: require a finite, identifiable stable-area fit')
    guard=strjoin({ ...
        '    % PHASE: require a finite, identifiable stable-area fit', ...
        '    ix_points=ix_points(isfinite(hgt(ix_points)) & isfinite(phuw(ix_points,k)));', ...
        '    if numel(ix_points)<10 || range(hgt(ix_points))<=eps(max(abs(hgt(ix_points))))', ...
        '        error(''PHASE:AtmosphereEstimation'',''Too few finite PS or no height diversity in the estimation area for interferogram %d.'',k);', ...
        '    end'},newline);
    if ~contains(fixed,anchor)
        error('PHASE:TrainCompatibility','Cannot verify the TRAIN linear stable-area estimator. Use the supported TRAIN runtime.');
    end
    fixed=strrep(fixed,anchor,[guard newline anchor]);
end
changed=~strcmp(source,fixed);if ~changed,return;end
backup=[file '.phase-original'];if ~isfile(backup),copyfile(file,backup);end
fid=fopen(file,'w');if fid<0,error('PHASE:TrainWrite','Cannot apply the TRAIN stable-area fix: %s',file);end
clean=onCleanup(@()fclose(fid));fprintf(fid,'%s',fixed); %#ok<NASGU>
clear aps_linear
end
