function datasets = listPsiDatasets(folder)
%LISTPSIDATASETS StaMPS PSI dataset folders in FOLDER.
%   DATASETS = phase_project.listPsiDatasets(FOLDER) returns the dir()
%   entries of the sub-folders named <orbit>_<first>_<last>, where <orbit>
%   is ASC (ascending) or DSC (descending, the name PHASE writes), plus the
%   descending spellings DES and DESC of earlier versions and other tools.
%
%   See also phase_project.orbitDirection.
datasets = [dir(fullfile(folder,'ASC_*')); dir(fullfile(folder,'DSC_*')); ...
    dir(fullfile(folder,'DES_*')); dir(fullfile(folder,'DESC_*'))];
datasets = datasets([datasets.isdir]);
end
