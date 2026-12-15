function atmosphereCheckpoint(workDir,cfg)
%ATMOSPHERECHECKPOINT Freeze merged stage-5 inputs before any TRAIN/unwrap.
% Only root MAT inputs are needed by stamps(6,...,'n'). PATCH rasters are
% deliberately not cloned. Derived atmosphere/unwrap/SCLA caches are excluded.
folder=fullfile(workDir,'files','atmosphere');if ~isfolder(folder),mkdir(folder);end
checkpoint=fullfile(folder,'checkpoint');
staging=[tempname(folder) '_checkpoint'];mkdir(staging);
clean=onCleanup(@()removeTemporary(staging)); %#ok<NASGU>
files=dir(fullfile(workDir,'*.mat'));
for k=1:numel(files)
    name=files(k).name;
    if isempty(regexp(name,'^(psver|ps\d+|rc\d+|pm\d+|ph\d+|bp\d+|hgt\d+|la\d+|ifgstd\d+|parms|localparms|no_ps_info)\.mat$','once')),continue;end
    copyfile(fullfile(workDir,name),fullfile(staging,name),'f');
end
if ~isfile(fullfile(staging,'psver.mat'))
    error('PHASE:AtmosphereCheckpoint','Merged Step 5 inputs are not available. Start at Step 5 or earlier.');
end
save(fullfile(staging,'comparison_config.mat'),'cfg','-v7');
if isfolder(checkpoint),rmdir(checkpoint,'s');end
movefile(staging,checkpoint);
% A new checkpoint invalidates every old comparison. Never display old
% correction-off results alongside newly processed atmospheric results.
for name={'comparison.mat','current.mat'}
    path=fullfile(folder,name{1});if isfile(path),delete(path);end
end
end
function removeTemporary(path)
if isfolder(path),rmdir(path,'s');end
end
