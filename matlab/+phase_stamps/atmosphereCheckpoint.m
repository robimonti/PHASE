function atmosphereCheckpoint(workDir,cfg)
%ATMOSPHERECHECKPOINT Save the StaMPS step-5 inputs for the correction-off branch.
%   phase_stamps.atmosphereCheckpoint(WORKDIR, CFG) is called after StaMPS
%   step 5, before any unwrapping or TRAIN correction, when
%   CFG.atmosphere_comparison is on. It copies the root MAT files that
%   stamps(6,...) needs (psver, ps, rc, pm, ph, bp, hgt, la, ifgstd, parms,
%   localparms, no_ps_info) and CFG to files/atmosphere/checkpoint.
%   PATCH folders and caches derived after step 5 (unwrapping, SCLA,
%   atmosphere) are not copied.
%
%   The copy is built in a temporary folder and moved into place only when
%   complete. A new checkpoint deletes the previous comparison results, so
%   old correction-off series are never shown next to a new run.
%
%   See also phase_stamps.compareAtmosphere, phase_stamps.runProcessing.

folder = fullfile(workDir,'files','atmosphere');
if ~isfolder(folder), mkdir(folder); end
checkpoint = fullfile(folder,'checkpoint');
staging = [tempname(folder) '_checkpoint'];
mkdir(staging);
clean = onCleanup(@()removeTemporary(staging)); %#ok<NASGU>

inputs = '^(psver|ps\d+|rc\d+|pm\d+|ph\d+|bp\d+|hgt\d+|la\d+|ifgstd\d+|parms|localparms|no_ps_info)\.mat$';
files = dir(fullfile(workDir,'*.mat'));
for k = 1:numel(files)
    name = files(k).name;
    if isempty(regexp(name,inputs,'once')), continue; end
    copyfile(fullfile(workDir,name),fullfile(staging,name),'f');
end
if ~isfile(fullfile(staging,'psver.mat'))
    error('PHASE:AtmosphereCheckpoint','Merged Step 5 inputs are not available. Start at Step 5 or earlier.');
end
save(fullfile(staging,'comparison_config.mat'),'cfg','-v7');

if isfolder(checkpoint), rmdir(checkpoint,'s'); end
movefile(staging,checkpoint);
for name = {'comparison.mat','current.mat'}
    path = fullfile(folder,name{1});
    if isfile(path), delete(path); end
end
end

function removeTemporary(path)
%REMOVETEMPORARY Delete the staging folder if the copy did not complete.
if isfolder(path), rmdir(path,'s'); end
end
