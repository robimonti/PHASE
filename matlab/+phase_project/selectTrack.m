function selectTrack(projectRoot, track)
%SELECTTRACK Make TRACK (its id) the active track of a project.
%   phase_project.selectTrack(PROJECTROOT, TRACK) changes the stack that
%   Preprocessing works on. Only the manifest changes.
%
%   See also phase_project.addTrack, phase_project.paths.
p = phase_project.paths(projectRoot);
track = char(string(track));
if ~any(strcmp({p.tracks.id},track))
    error('PHASE:TrackUnknown','The project has no track "%s".',track);
end
phase_project.saveTracks(p.root,p.tracks,track);
end
