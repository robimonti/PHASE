function valueType = tsValueType(workDir, cfg)
%TSVALUETYPE ps_plot series exported by the last run, or ''.
%   VALUETYPE = phase_stamps.tsValueType(WORKDIR, CFG) reads the
%   series metadata in EXPORT; without it, the expected series is chosen
%   from CFG and the first ps_plot_ts_<type>.mat found is used. Returns ''
%   for wrapped-phase runs or when no series exists yet.
valueType = '';
if strcmp(char(string(cfg.ph_output)), 'wrapped')
    return
end

metadataPath = fullfile(workDir,'EXPORT', ...
    [char(string(cfg.export_name)) '_series.json']);
if isfile(metadataPath)
    try
        metadata = jsondecode(fileread(metadataPath));
        candidate = char(string(metadata.valueType));
        if any(strcmp(candidate,{'v-do','v-dao','v-dso','v-d'})) && ...
                isfile(fullfile(workDir,['ps_plot_ts_' candidate '.mat']))
            valueType = candidate;
            return
        end
    catch
        % A legacy or incomplete metadata file falls back to the MAT files.
    end
end

correctionRequested = cfg.train_flag == 0 && ...
    strcmpi(char(string(cfg.subtr_tropo)),'y');
try
    expected = phase_stamps.chooseExportValueType( ...
        cfg.export_atmosphere,correctionRequested, ...
        str2double(char(string(cfg.stamps_last_step))),cfg.ph_output);
catch
    expected = 'v-do'; % A temporarily invalid form should not break the UI.
end
candidates = [{expected},setdiff({'v-do','v-dao','v-dso','v-d'}, ...
    {expected},'stable')];
for k = 1:numel(candidates)
    if isfile(fullfile(workDir,['ps_plot_ts_' candidates{k} '.mat']))
        valueType = candidates{k};
        return
    end
end
end
