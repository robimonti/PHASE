function [cfg, info] = loadConfig(workDir)
%LOADCONFIG Load the StaMPS configuration of a dataset.
%   [CFG, INFO] = phase_stamps.loadConfig(WORKDIR) reads
%   WORKDIR/input_StaMPS.mat. Fields added after the file was written are
%   filled in so that the former behaviour is kept (e.g. the time windows
%   default to time_span) and are listed in INFO.migratedFields. Without a
%   file CFG is the default configuration. INFO also has fields exists and
%   path.
%
%   See also phase_stamps.saveConfig.

defaults = phase_stamps.defaultConfig();
matPath = fullfile(workDir, 'input_StaMPS.mat');
info = struct('exists', false, 'migratedFields', {{}}, 'path', matPath);

if exist(matPath, 'file') ~= 2
    cfg = defaults;
    return
end

raw = load(matPath);
cfg = raw;
% Diagnostic maps now belong to the dedicated interactive results panel.
if isfield(cfg,'export_grid_diagnostics'),cfg=rmfield(cfg,'export_grid_diagnostics');end
% ERA5 files are always cached in the user profile (prefdir/PHASE/era5).
if isfield(cfg,'era5_cache'),cfg=rmfield(cfg,'era5_cache');end
% StaMPS 4.1 ignores these in single-master PS processing (7.5.1).
if isfield(cfg,'unwrap_alpha'),cfg=rmfield(cfg,'unwrap_alpha');end
if isfield(cfg,'unwrap_hold_good_values'),cfg=rmfield(cfg,'unwrap_hold_good_values');end
defaultNames = fieldnames(defaults);
for k = 1:numel(defaultNames)
    name = defaultNames{k};
    if ~isfield(cfg, name)
        if strcmp(name,'export_atmosphere')
            % Preserve old export behaviour: TRAIN meant v-dao; no TRAIN v-do.
            if isfield(cfg,'train_flag') && isfield(cfg,'subtr_tropo') && ...
                    cfg.train_flag == 0 && strcmpi(char(string(cfg.subtr_tropo)),'y')
                cfg.export_atmosphere = 'corrected';
            else
                cfg.export_atmosphere = 'standard';
            end
        elseif any(strcmp(name, {'weed_time_win','unwrap_time_win','scn_time_win'})) && ...
                isfield(cfg, 'time_span')
            cfg.(name) = cfg.time_span;
        else
            cfg.(name) = defaults.(name);
        end
        info.migratedFields{end+1} = name;
    end
end

cfg.stamps_first_step = char(string(cfg.stamps_first_step));
cfg.stamps_last_step = char(string(cfg.stamps_last_step));
cfg.master_date = char(string(cfg.master_date));
cfg.utc_time = char(string(cfg.utc_time));
cfg.export_name = char(string(cfg.export_name));
cfg.installation_folder = char(string(cfg.installation_folder));
cfg.project_path = char(string(cfg.project_path));
cfg.ph_output = char(string(cfg.ph_output));
info.exists = true;
end
