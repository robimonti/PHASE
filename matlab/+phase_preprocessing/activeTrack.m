function track = activeTrack(rootDir)
%ACTIVETRACK Track that Preprocessing works on.
%   TRACK = phase_preprocessing.activeTrack(ROOTDIR) returns the active
%   track (id, name, folder) of the PHASE project at ROOTDIR, or [] for a
%   project without tracks or a PHASE 6 folder.
%
%   See also phase_project.paths, phase_project.addTrack.
track = [];
rootDir = char(string(rootDir));
if ~isfile(fullfile(rootDir,'phase-project.json')), return; end
p = phase_project.paths(rootDir);
if isempty(p.track), return; end
track = p.tracks(strcmp({p.tracks.id},p.track));
end
