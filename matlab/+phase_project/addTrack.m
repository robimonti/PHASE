function track = addTrack(projectRoot, name, currentName)
%ADDTRACK Add a SAR track (orbit or sensor) to a project and make it active.
%   TRACK = phase_project.addTrack(PROJECTROOT, NAME) creates the SNAP
%   stack folder PREPROCESSING/TRACK_<id> of a new track called NAME, copies
%   the preprocessing configuration of the active track into it (area,
%   software, parameters; the master is chosen again automatically) and
%   makes it the active track. TRACK has fields id, name and folder.
%
%   The first time, the stack already in the project becomes a track too,
%   called CURRENTNAME (default 'Track 1'), in place: no file is moved. Its
%   StaMPS datasets are marked as belonging to it (phase_track.json).
%
%   See also phase_project.paths, phase_project.selectTrack.
[~,p] = phase_project.open(projectRoot);
tracks = p.tracks;
if isempty(tracks)
    if nargin < 3 || isempty(strtrim(char(string(currentName))))
        currentName = 'Track 1';
    end
    currentName = strtrim(char(string(currentName)));
    tracks = struct('id',trackId(currentName,{}),'name',currentName,'folder','');
    datasets = phase_project.listPsiDatasets(p.stamps);
    for k = 1:numel(datasets)
        folder = fullfile(datasets(k).folder,datasets(k).name);
        if ~isfile(fullfile(folder,'phase_track.json'))
            phase_project.writeJson(fullfile(folder,'phase_track.json'), ...
                struct('id',tracks.id,'name',tracks.name));
        end
    end
end
name = strtrim(char(string(name)));
if isempty(name)
    error('PHASE:TrackNameMissing','Give the new track a name.');
end
if any(strcmpi({tracks.name},name))
    error('PHASE:TrackExists','The project already has a track called "%s".',name);
end
id = trackId(name,{tracks.id});
track = struct('id',id,'name',name,'folder',['TRACK_' id]);
target = fullfile(p.preprocessingRoot,track.folder);
[ok,message] = mkdir(target);
if ~ok, error('PHASE:TrackCreateFailed','%s',message); end
source = fullfile(p.preprocessing,'input_preprocessing.mat');
if isfile(source)
    data = load(source);
    % A new stack starts from the beginning, master preparation included
    % (master_processing = 0 means "process the master", see
    % phase_preprocessing.saveConfig).
    data.auto_master = 1;
    data.first_step = 1;
    data.master_processing = 0;
    save(fullfile(target,'input_preprocessing.mat'),'-struct','data','-mat');
end
tracks(end+1) = track;
phase_project.saveTracks(p.root,tracks,track.id);
end

function id = trackId(name, existing)
%TRACKID Short folder-safe identifier of NAME, unique among EXISTING.
base = regexprep(name,'[^A-Za-z0-9]+','-');
base = regexprep(base,'^-+|-+$','');
if isempty(base), base = 'Track'; end
base = base(1:min(end,32));
id = base;
n = 2;
while any(strcmpi(existing,id))
    id = sprintf('%s-%d',base,n);
    n = n + 1;
end
end
