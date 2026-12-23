function data = tsPickerSeries(workDir, cfg)
%TSPICKERSERIES Time series shown on the TS Points page.
%   DATA = phase_stamps.tsPickerSeries(WORKDIR, CFG) loads
%   ps_plot_ts_<type>.mat of the last unwrapped run of WORKDIR and returns
%   a struct with fields:
%     matPath    - the MAT file (input of ts_export_batch)
%     valueType  - v-d, v-do, v-dao or v-dso
%     exportName - CFG.export_name
%     lonlat     - PS positions [lon lat]
%     ph_mm      - displacement of each PS at each date [mm]
%     day        - acquisition dates (datenum)
%     rate       - linear LOS rate of each PS [mm/yr], for the map colours
%   Adds the StaMPS installation of CFG to the path, for ts_export_batch.
%
%   The complete export already exists; the page only exports chosen points.
%
%   See also phase_stamps.tsValueType, phase_stamps.readTsPointList.

if ~isfolder(workDir)
    error('PHASE_StaMPS:workDirMissing', ...
        'Cannot resolve the StaMPS processing folder: %s', workDir);
end
if isfolder(cfg.installation_folder)
    addpath(fullfile(cfg.installation_folder, 'matlab'));
    addpath(fullfile(cfg.installation_folder, 'matlab_compat'));
end

valueType = phase_stamps.tsValueType(workDir,cfg);
if isempty(valueType)
    if strcmp(char(string(cfg.ph_output)),'wrapped')
        error('PHASE_StaMPS:wrappedNoPicker', ...
            'TS Points is for unwrapped displacement. Wrapped phase is already exported in EXPORT.');
    end
    error('PHASE_StaMPS:tsDataMissing', ...
        'No displacement time series is available yet. Complete StaMPS Step 7 first.');
end

matPath = fullfile(workDir,['ps_plot_ts_' valueType '.mat']);
series = load(matPath,'ph_mm','lonlat','day');
if size(series.ph_mm,1) ~= size(series.lonlat,1) || ...
        size(series.ph_mm,2) ~= numel(series.day) || ...
        any(~isfinite(series.day(:))) || numel(unique(series.day)) < 2
    error('PHASE_StaMPS:pickerSeriesInvalid', ...
        'The StaMPS time-series MAT file has inconsistent points or dates.');
end

% Linear rate for the map colours only (as in the former MATLAB picker).
years = (double(series.day(:))-double(series.day(1)))/365.25;
rate = nan(size(series.lonlat,1),1);
centeredYears = years-mean(years);
completeRows = all(isfinite(series.ph_mm),2);
rate(completeRows) = double(series.ph_mm(completeRows,:))*centeredYears / ...
    sum(centeredYears.^2);
for k = find(~completeRows)'
    values = double(series.ph_mm(k,:))';
    valid = isfinite(values) & isfinite(years);
    if nnz(valid) >= 2
        fit = polyfit(years(valid),values(valid),1);
        rate(k) = fit(1);
    end
end

data = struct('matPath',matPath,'valueType',valueType, ...
    'exportName',char(string(cfg.export_name)), ...
    'lonlat',double(series.lonlat),'ph_mm',series.ph_mm, ...
    'day',double(series.day(:)),'rate',rate);
end
