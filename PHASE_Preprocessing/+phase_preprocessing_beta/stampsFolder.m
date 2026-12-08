function folder = stampsFolder(projectRoot)
%STAMPSFOLDER Folder receiving the StaMPS datasets (ASC_* / DES_*).
%   FOLDER = phase_preprocessing_beta.stampsFolder(PROJECTROOT) returns the
%   StaMPS folder of a PHASE project (created if needed), or PROJECTROOT
%   itself for a PHASE 6 installation folder.

projectRoot = char(string(projectRoot));
if isfile(fullfile(projectRoot, 'phase-project.json'))
    [~, paths] = phase_project.open(projectRoot);
    folder = paths.stamps;
    if ~isfolder(folder), mkdir(folder); end
else
    folder = projectRoot;
end
end
