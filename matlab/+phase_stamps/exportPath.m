function pathValue = exportPath(projectRoot, masterDate, track)
%EXPORTPATH Folder of the SNAP export INSAR_<MASTERDATE>.
%   PATHVALUE = phase_stamps.exportPath(PROJECTROOT, MASTERDATE)
%   returns the export folder in the preprocessing folder of a PHASE
%   project, or in PROJECTROOT/PHASE_Preprocessing for a PHASE 6 folder.
%   MASTERDATE must be yyyymmdd.
%
%   PATHVALUE = phase_stamps.exportPath(PROJECTROOT, MASTERDATE, TRACK)
%   looks in the stack of TRACK (see phase_project.paths). Without TRACK,
%   in a project with several tracks, the active track is used when it
%   holds the export, otherwise the first track that does.

projectRoot = char(string(projectRoot));
masterDate = char(string(masterDate));
if nargin < 3, track = ''; end
track = char(string(track));
if isempty(regexp(masterDate,'^\d{8}$','once'))
    error('PHASE_StaMPS:invalidMasterDate', ...
        'Master date must be YYYYMMDD.');
end
if isfile(fullfile(projectRoot,'phase-project.json'))
    [~,p] = phase_project.open(projectRoot);
    if ~isempty(track) && any(strcmp({p.tracks.id},track))
        p = phase_project.paths(projectRoot,track);
        pathValue = fullfile(p.preprocessing,['INSAR_' masterDate]);
        return
    end
    pathValue = fullfile(p.preprocessing,['INSAR_' masterDate]);
    if ~isfolder(pathValue)
        for k = 1:numel(p.tracks)
            candidate = fullfile(p.preprocessingRoot,p.tracks(k).folder, ...
                ['INSAR_' masterDate]);
            if isfolder(candidate), pathValue = candidate; return; end
        end
    end
else
    pathValue = fullfile(projectRoot,'PHASE_Preprocessing', ...
        ['INSAR_' masterDate]);
end
end
