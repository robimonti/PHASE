function renameTrack(projectRoot, track, name)
%RENAMETRACK Change the name shown for a track.
%   phase_project.renameTrack(PROJECTROOT, TRACK, NAME) keeps its id and
%   folder, so StaMPS datasets and their names are not affected.
%
%   See also phase_project.addTrack.
p = phase_project.paths(projectRoot);
track = char(string(track));
name = strtrim(char(string(name)));
index = find(strcmp({p.tracks.id},track),1);
if isempty(index)
    error('PHASE:TrackUnknown','The project has no track "%s".',track);
end
if isempty(name)
    error('PHASE:TrackNameMissing','Give the track a name.');
end
others = p.tracks([1:index-1 index+1:end]);
if any(strcmpi({others.name},name))
    error('PHASE:TrackExists','The project already has a track called "%s".',name);
end
p.tracks(index).name = name;
phase_project.saveTracks(p.root,p.tracks,p.track);
end
