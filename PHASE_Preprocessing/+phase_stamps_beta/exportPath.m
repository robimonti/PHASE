function pathValue = exportPath(projectRoot, masterDate)
%EXPORTPATH Folder of the SNAP export INSAR_<MASTERDATE>.
%   PATHVALUE = phase_stamps_beta.exportPath(PROJECTROOT, MASTERDATE)
%   returns the export folder in the preprocessing folder of a PHASE
%   project, or in PROJECTROOT/PHASE_Preprocessing for a PHASE 6 folder.
%   MASTERDATE must be yyyymmdd.

projectRoot = char(string(projectRoot));
masterDate = char(string(masterDate));
if isempty(regexp(masterDate,'^\d{8}$','once'))
    error('PHASE_StaMPS_beta:invalidMasterDate', ...
        'Master date must be YYYYMMDD.');
end
if isfile(fullfile(projectRoot,'phase-project.json'))
    [~,p] = phase_project.open(projectRoot);
    pathValue = fullfile(p.preprocessing,['INSAR_' masterDate]);
else
    pathValue = fullfile(projectRoot,'PHASE_Preprocessing', ...
        ['INSAR_' masterDate]);
end
end
