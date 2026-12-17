function track = datasetTrack(datasetFolder)
%DATASETTRACK Track a StaMPS dataset was made from.
%   TRACK = phase_project.datasetTrack(DATASETFOLDER) returns the track id
%   stored in DATASETFOLDER/phase_track.json, or '' for a dataset of a
%   project without tracks.
%
%   See also phase_project.addTrack, phase_project.paths.
track = '';
file = fullfile(char(string(datasetFolder)),'phase_track.json');
if ~isfile(file), return; end
try
    data = jsondecode(fileread(file));
    track = char(string(data.id));
catch
    track = '';
end
end
