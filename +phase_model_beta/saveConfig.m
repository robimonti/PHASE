function [pathValue,config] = saveConfig(rootDir,config)
%SAVECONFIG Save the Model configuration of a project.
%   [PATHVALUE, CONFIG] = phase_model_beta.saveConfig(ROOTDIR, CONFIG)
%   writes CONFIG to ROOTDIR/input_model.mat (default ROOTDIR:
%   phase_model_beta.projectRoot) and returns the file path and the saved
%   configuration. Manual query points are first written to their TXT file.
%   The file is written to a temporary file and then moved into place, so
%   it is never left half-written; the previous version is kept as .bak.
%
%   See also phase_model_beta.loadConfig.

if nargin < 1 || isempty(rootDir)
    rootDir = phase_model_beta.projectRoot();
end
config=phase_model_beta.materializeQueryPoints(config,rootDir);
pathValue = fullfile(rootDir,'input_model.mat');
backup = [pathValue '.bak'];
temporary = [tempname(rootDir) '.mat'];
cleanup = onCleanup(@() removeTemporary(temporary)); %#ok<NASGU>
save(temporary,'config','-mat');
if isfile(pathValue)
    copyfile(pathValue,backup,'f');
end
[ok,message] = movefile(temporary,pathValue,'f');
if ~ok
    error('PHASE_Model_beta:saveFailed','Could not save %s: %s',pathValue,message);
end
end

function removeTemporary(pathValue)
%REMOVETEMPORARY Delete the temporary file if it still exists.
if isfile(pathValue)
    try, delete(pathValue); catch, end
end
end
