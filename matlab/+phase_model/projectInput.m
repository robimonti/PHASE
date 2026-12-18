function [file,source] = projectInput(root)
%PROJECTINPUT Most recent displacement export of the active SAR track.
%   A published copy and its dataset-local original are both valid inputs.
%   Match the PSI export name or a displacement sidecar so auxiliary CSVs
%   (geometry, atmosphere and wrapped phase) never become model inputs.
file = '';
source = '';
p = phase_project.paths(root);
datasets = phase_project.activeDatasets(p);
latest = -Inf;
for k = 1:numel(datasets)
    dataset = datasets(k).name;
    work = fullfile(p.stamps,dataset);
    cfg = phase_stamps.loadConfig(work);
    for folder = {fullfile(p.exports,dataset),fullfile(work,'EXPORT')}
        files = [dir(fullfile(folder{1},'*.csv')); dir(fullfile(folder{1},'*.xlsx'))];
        for n = 1:numel(files)
            entry = files(n);
            if entry.isdir || entry.datenum <= latest, continue; end
            [~,base] = fileparts(entry.name);
            metadata = phase_stamps.seriesMetadata(folder{1},base);
            if isfield(metadata,'quantity')
                accepted = strcmpi(metadata.quantity,'line-of-sight displacement');
            else
                accepted = strcmp(base,cfg.export_name);
            end
            if accepted
                latest = entry.datenum;
                file = fullfile(entry.folder,entry.name);
                source = sprintf('Latest PSI export from %s',dataset);
            end
        end
    end
end
end
