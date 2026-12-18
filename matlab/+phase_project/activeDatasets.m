function entries = activeDatasets(paths)
%ACTIVEDATASETS PSI datasets of the active stack, newest first.
entries = phase_project.listPsiDatasets(paths.stamps);
if ~isempty(paths.track)
    keep = arrayfun(@(d) strcmp(paths.track, ...
        phase_project.datasetTrack(fullfile(d.folder,d.name))),entries);
    entries = entries(keep);
end
[~,order] = sort([entries.datenum],'descend');
entries = entries(order);
end
