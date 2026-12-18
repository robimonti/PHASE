function name = exportTrack(file)
%EXPORTTRACK Track label associated with an export in the project layout.
name = '';
folder = fileparts(file);
root = phase_project.findRoot(folder);
if isempty(root), return; end
p = phase_project.paths(root);
[dataset,leaf] = fileparts(folder);
if ~strcmpi(leaf,'EXPORT'), dataset = fullfile(p.stamps,leaf); end
id = phase_project.datasetTrack(dataset);
track = p.tracks(strcmp({p.tracks.id},id));
if ~isempty(track), name = track.name; end
end
