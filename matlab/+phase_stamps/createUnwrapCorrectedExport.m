function result = createUnwrapCorrectedExport(workDir, exportName, groupIds, options, snapshot)
%CREATEUNWRAPCORRECTEDEXPORT Write a copy of a PSI export without unwrapping jumps.
%   RESULT = phase_stamps.createUnwrapCorrectedExport(WORKDIR, EXPORTNAME,
%   GROUPIDS) detects the unwrapping jumps of WORKDIR/EXPORT/EXPORTNAME
%   with phase_stamps.detectUnwrapJumps, removes those of the groups
%   GROUPIDS with phase_stamps.correctUnwrapJumps and writes
%   EXPORTNAME_unwNN.xlsx/.csv with its _series.json. The original export
%   is never modified.
%
%   RESULT = phase_stamps.createUnwrapCorrectedExport(..., OPTIONS) passes
%   OPTIONS to the detection (use the same options shown to the user, so
%   the group numbers match); OPTIONS.name sets the new export name.
%
%   (..., SNAPSHOT) uses the displayed detection captured by unwrapSnapshot,
%   rejecting changed source data, wavelength or detection settings before writing.
%
%   RESULT has the fields name, xlsx, csv, json, published, detection and
%   applied. The JSON field "unwrapCorrection" records the half
%   wavelength, the detection options, every applied correction with its
%   PS numbers, and the groups left uncorrected.
%
%   See also phase_stamps.detectUnwrapJumps, phase_stamps.writeDerivedExport.

if nargin < 4 || isempty(options), options = struct(); end
if isempty(groupIds)
    error('PHASE:UnwrapGroup','Select at least one group to correct.');
end
exportFolder = fullfile(workDir,'EXPORT');
series = phase_project.readSeriesExport(phase_stamps.seriesExportPath(exportFolder,exportName));
halfWavelength = phase_stamps.exportHalfWavelength(workDir,exportName);
detectionOptions = rmfieldIfPresent(options,'name');
if nargin>=5
    current=phase_stamps.unwrapSnapshot(series,snapshot.detection);
    if ~strcmp(current.fingerprint,snapshot.fingerprint) || ...
            halfWavelength~=snapshot.detection.halfWavelengthMm
        error('PHASE:UnwrapStaleDetection','The source export changed. Check the export again before correcting it.');
    end
    for name=fieldnames(detectionOptions)'
        if ~isfield(snapshot.detection.options,name{1}) || ...
                ~isequaln(detectionOptions.(name{1}),snapshot.detection.options.(name{1}))
            error('PHASE:UnwrapStaleDetection','Detection settings changed. Check the export again before correcting it.');
        end
    end
    detection=snapshot.detection;
else
    detection = phase_stamps.detectUnwrapJumps(series,halfWavelength,detectionOptions);
end
[corrected, applied] = phase_stamps.correctUnwrapJumps(series,detection,groupIds);

correctedIds = [applied.id];
skipped = detection.groups(~ismember([detection.groups.id],correctedIds));
pointIds = series.pointId(:)';
for k = 1:numel(applied)
    group = detection.groups([detection.groups.id] == applied(k).id);
    applied(k).pointIds = pointIds(group.pointIndices);
end
unwrapCorrection = struct();
unwrapCorrection.halfWavelengthMm = halfWavelength;
unwrapCorrection.options = detection.options;
unwrapCorrection.applied = applied;
unwrapCorrection.notApplied = struct('id',{skipped.id},'type',{skipped.type}, ...
    'epochIndex',{skipped.epochIndex},'cycles',{skipped.cycles}, ...
    'pointCount',{skipped.pointCount},'status',{skipped.status});
unwrapCorrection.isolatedCandidates = detection.isolatedCount;
unwrapCorrection.note = ['Jumps of whole half wavelengths removed from the listed PS. ' ...
    'Velocities changed by the least-squares rate of each correction.'];

newName = '';
if isfield(options,'name'), newName = options.name; end
if strcmp(char(string(newName)),exportName)
    error('PHASE:DerivedExportName','The corrected export cannot replace the original export.');
end
result = phase_stamps.writeDerivedExport(workDir,exportName,corrected, ...
    'unw','unwrapCorrection',unwrapCorrection,newName);
result.detection = detection;
result.applied = applied;
end

function value = rmfieldIfPresent(value,name)
% VALUE without field NAME, if it has it.
if isfield(value,name), value = rmfield(value,name); end
end
