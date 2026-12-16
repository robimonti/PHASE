function saveTracks(projectRoot, tracks, activeTrack)
%SAVETRACKS Write the tracks and the active track to the project manifest.
%   phase_project.saveTracks(PROJECTROOT, TRACKS, ACTIVETRACK) keeps every
%   other field of phase-project.json.
%
%   See also phase_project.trackList, phase_project.addTrack.
[project,p] = phase_project.open(projectRoot);
if ~isempty(activeTrack) && ~any(strcmp({tracks.id},activeTrack))
    error('PHASE:TrackUnknown','The project has no track "%s".',activeTrack);
end
project.tracks = num2cell(tracks(:)');
project.activeTrack = char(string(activeTrack));
phase_project.writeJson(p.manifest,project);
end
