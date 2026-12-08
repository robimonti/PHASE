function saveConfig(workDir, cfg)
%SAVECONFIG Save the StaMPS configuration of a dataset.
%   phase_stamps_beta.saveConfig(WORKDIR, CFG) writes the fields of CFG as
%   variables of WORKDIR/input_StaMPS.mat (the PHASE 6 layout read by
%   runProcessing). The file is written to a temporary file and then moved
%   into place; the previous version is kept as .bak.
%
%   See also phase_stamps_beta.loadConfig.

matPath = fullfile(workDir, 'input_StaMPS.mat');
if ~isfolder(workDir)
    error('PHASE_StaMPS_beta:workDirMissing', ...
        'Processing folder does not exist: %s', workDir);
end

temporary = fullfile(workDir, 'input_StaMPS.tmp.mat');
if exist(temporary, 'file') == 2
    builtin('delete', temporary);
end
save(temporary, '-struct', 'cfg', '-mat');

% Avoid leaving a partially-written configuration if MATLAB is interrupted.
if exist(matPath, 'file') == 2
    backup = [matPath '.bak'];
    copyfile(matPath, backup, 'f');
end
movefile(temporary, matPath, 'f');
end
