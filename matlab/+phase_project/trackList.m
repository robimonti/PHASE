function tracks = trackList(manifest)
%TRACKLIST Tracks listed in a project manifest.
%   TRACKS = phase_project.trackList(MANIFEST) returns a struct array with
%   fields id, name and folder (relative to the preprocessing folder; empty
%   for the stack that was in the project before tracks were added). A
%   manifest without tracks gives an empty array.
%
%   See also phase_project.paths, phase_project.addTrack.
tracks = struct('id',{},'name',{},'folder',{});
if ~isstruct(manifest) || ~isfield(manifest,'tracks') || isempty(manifest.tracks)
    return
end
entries = manifest.tracks;
if iscell(entries)
    entries = entries(cellfun(@isstruct,entries));
else
    entries = num2cell(entries);
end
for k = 1:numel(entries)
    entry = entries{k};
    if ~isfield(entry,'id'), continue; end
    id = char(string(entry.id));
    if isempty(id) || any(strcmp({tracks.id},id)), continue; end
    name = id;
    if isfield(entry,'name') && ~isempty(entry.name), name = char(string(entry.name)); end
    folder = '';
    if isfield(entry,'folder') && ~isempty(entry.folder), folder = char(string(entry.folder)); end
    tracks(end+1) = struct('id',id,'name',name,'folder',folder); %#ok<AGROW>
end
end
