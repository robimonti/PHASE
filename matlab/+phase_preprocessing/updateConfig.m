function cfg = updateConfig(cfg,stack,finish)
%UPDATECONFIG Configuration of a stack update.
%   CFG = phase_preprocessing.updateConfig(CFG, STACK) replaces the
%   settings that the existing stack fixes (AOI, DEMs, polarisation,
%   optional products) with those used to build it, and keeps the
%   products a later update needs. STACK is phase_preprocessing.stackStatus.
%   With FINISH true the configuration resumes an interrupted run from
%   STACK.finishStep on the whole stack instead of adding images.
if nargin < 3, finish = false; end
names = fieldnames(stack.settings);
for k = 1:numel(names), cfg.(names{k}) = stack.settings.(names{k}); end
if cfg.auto_epsg
    cfg.epsg_code = phase_preprocessing.estimateEpsg(cfg.lon_min,cfg.lat_min,cfg.lon_max,cfg.lat_max);
end
cfg.process_master = false;
cfg.remove_coreg_after_processing = false;
cfg.update_processed_data = ~finish;
cfg.first_step = 1;
if finish, cfg.first_step = stack.finishStep; end
end
