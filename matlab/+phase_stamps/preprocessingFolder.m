function folder = preprocessingFolder(cfg)
%PREPROCESSINGFOLDER SNAP stack folder a StaMPS dataset comes from.
%   FOLDER = phase_stamps.preprocessingFolder(CFG) returns the
%   preprocessing folder of track CFG.project_track of the PHASE project
%   CFG.project_path (the active track when CFG.project_track is empty or
%   unknown), or CFG.project_path for a PHASE 6 folder.
%
%   See also phase_stamps.exportPath, phase_project.datasetTrack.
root = char(string(cfg.project_path));
folder = root;
if isempty(root) || ~isfile(fullfile(root,'phase-project.json')), return; end
folder = trackPaths(root,trackOf(cfg)).preprocessing;
end

function track = trackOf(cfg)
track = '';
if isfield(cfg,'project_track'), track = char(string(cfg.project_track)); end
end

function p = trackPaths(root, track)
p = phase_project.paths(root);
if ~isempty(track) && any(strcmp({p.tracks.id},track))
    p = phase_project.paths(root,track);
end
end
