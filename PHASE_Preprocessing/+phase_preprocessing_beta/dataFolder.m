function folder = dataFolder(rootDir)
%DATAFOLDER Folder holding the preprocessing data of a project.
%   FOLDER = phase_preprocessing_beta.dataFolder(ROOTDIR) returns the
%   preprocessing folder of the PHASE project ROOTDIR (phase-project.json),
%   or ROOTDIR/PHASE_Preprocessing for a PHASE 6 installation folder.

rootDir = char(string(rootDir));
if isfile(fullfile(rootDir,'phase-project.json'))
    [~,p] = phase_project.open(rootDir);
    folder = p.preprocessing;
else
    folder = fullfile(rootDir,'PHASE_Preprocessing');
end
end
