function [errors, warnings] = validateConfig(cfg, forStart)
%VALIDATECONFIG Check a StaMPS configuration before saving or running.
%   [ERRORS, WARNINGS] = phase_stamps.validateConfig(CFG, FORSTART)
%   returns cell arrays of messages. With FORSTART true (default false)
%   an incomplete StaMPS installation or a missing project folder is an
%   error and the PSI sub-area is checked against the SNAP export; when
%   only saving, installation and project problems are warnings.

if nargin < 2, forStart = false; end
errors = {};
warnings = {};
if ~any(strcmp(cfg.psi_area_mode,{'full','subarea'}))
    errors{end+1}='PSI processing area must be full or subarea.';
elseif strcmp(cfg.psi_area_mode,'subarea')
    try,phase_stamps.validatePsiPolygon(cfg.psi_polygon);
    catch ME,errors{end+1}=ME.message;end
    if forStart
        if cfg.stamps_preparation==0 && ~strcmp(cfg.stamps_first_step,'1')
            errors{end+1}='Preparing a PSI sub-area requires first step 1; disable Prepare data to resume an existing area from a later step.';
        end
        try,phase_stamps.psiGrid(cfg);
        catch ME,errors{end+1}=ME.message;end
    end
end

if numel(cfg.master_date) ~= 8 || any(~isstrprop(cfg.master_date, 'digit'))
    errors{end+1} = 'Master date must contain exactly eight digits (YYYYMMDD).';
end
if isempty(regexp(cfg.utc_time, '^([01]\d|2[0-3]):[0-5]\d$', 'once'))
    errors{end+1} = 'UTC time must use HH:MM (00:00 to 23:59).';
end
if ~any(strcmp(cfg.stamps_first_step, {'1','2','3','4','5','6','7','8'}))
    errors{end+1} = 'StaMPS first step must be between 1 and 8.';
end
if ~any(strcmp(cfg.stamps_last_step, {'7','8'}))
    errors{end+1} = 'StaMPS last step must be 7 or 8.';
elseif str2double(cfg.stamps_first_step) > str2double(cfg.stamps_last_step)
    errors{end+1} = 'StaMPS first step cannot be after the last step.';
end
if ~any(strcmp(cfg.ph_output, {'wrapped','unwrapped'}))
    errors{end+1} = 'Phase output must be wrapped or unwrapped.';
elseif strcmp(cfg.ph_output,'wrapped')
    if str2double(cfg.stamps_first_step) > 5
        errors{end+1} = 'Wrapped phase stops after StaMPS Step 5; first step cannot be later than 5.';
    end
    warnings{end+1} = 'Wrapped phase runs through Step 5 and exports phase in radians, not displacement.';
end
if ~any(strcmp(cfg.export_atmosphere,{'dem','standard','corrected'}))
    errors{end+1} = 'Export atmospheric treatment must be dem, standard or corrected.';
elseif strcmp(cfg.export_atmosphere,'corrected')
    if ~strcmp(cfg.ph_output,'unwrapped')
        errors{end+1} = 'Atmosphere-corrected export requires unwrapped displacement.';
    end
    trainConfigured = cfg.train_flag == 0 && strcmpi(cfg.subtr_tropo,'y');
    if ~trainConfigured && ~strcmp(cfg.stamps_last_step,'8')
        errors{end+1} = 'Without TRAIN, atmosphere-corrected export requires StaMPS Step 8.';
    elseif trainConfigured && strcmp(cfg.stamps_last_step,'8')
        warnings{end+1} = ['Both corrections are configured. Export uses TRAIN ', ...
            'v-dao; Step 8 is computed but not additionally subtracted.'];
    end
end
% Atmospheric correction: method, areas drawn on the map, and a warning
% when the linear fit would use every PS (height-correlated deformation
% would be removed with the atmosphere).
if ~any(strcmp(cfg.tropo_method,{'a_linear','a_gacos','a_era5'}))
    errors{end+1} = 'Unsupported TRAIN tropospheric method.';
end
for name = {'atmosphere_estimation_polygon','atmosphere_validation_polygon'}
    if ~isempty(cfg.(name{1}))
        try
            phase_stamps.validatePsiPolygon(cfg.(name{1}));
        catch ME
            errors{end+1} = ME.message; %#ok<AGROW>
        end
    end
end
if cfg.train_flag == 0 && strcmpi(cfg.subtr_tropo,'y') && strcmp(cfg.tropo_method,'a_linear') ...
        && isempty(cfg.atmosphere_estimation_polygon)
    warnings{end+1} = ['Linear correction uses the entire AOI. A known stable estimation area ' ...
        'is recommended to protect height-correlated deformation.'];
end
selectionMethod = upper(strtrim(char(string(cfg.select_method))));
if ~any(strcmp(selectionMethod,{'PERCENT','DENSITY'}))
    errors{end+1} = 'Selection method must be PERCENT or DENSITY.';
elseif strcmp(selectionMethod,'PERCENT') && ...
        (~isfinite(cfg.percent_rand) || cfg.percent_rand < 0 || cfg.percent_rand > 100)
    errors{end+1} = 'Random percentage must be between 0 and 100.';
elseif strcmp(selectionMethod,'DENSITY') && ...
        (~isfinite(cfg.density_rand) || cfg.density_rand <= 0)
    errors{end+1} = 'Random density must be greater than zero.';
end
if any([cfg.weed_time_win cfg.unwrap_time_win cfg.scn_time_win] < 0)
    errors{end+1} = 'Temporal windows cannot be negative.';
end
if cfg.weed_standard_dev < 0 || cfg.weed_standard_dev > 100
    errors{end+1} = 'Weeding standard deviation must be between 0 and 100.';
elseif abs(cfg.weed_standard_dev * 100 - round(cfg.weed_standard_dev * 100)) > 1e-9
    errors{end+1} = 'Weeding standard deviation accepts at most two decimal places.';
end
if cfg.n_cores < 1 || mod(cfg.n_cores, 1) ~= 0
    errors{end+1} = 'Number of cores must be a positive integer.';
end
if isempty(strtrim(cfg.export_name))
    errors{end+1} = 'Export filename cannot be empty.';
end

if forStart
    runtime = phase_stamps.inspectStaMPSInstallation( ...
        cfg.installation_folder,ispc);
    errors = [errors runtime.errors];
    if ~isfolder(cfg.project_path)
        errors{end+1} = ['PHASE project folder does not exist: ' cfg.project_path];
    end
else
    if ~isempty(cfg.installation_folder)
        runtime = phase_stamps.inspectStaMPSInstallation( ...
            cfg.installation_folder,ispc);
        for k = 1:numel(runtime.errors)
            warnings{end+1} = runtime.errors{k}; %#ok<AGROW>
        end
    end
    if ~isempty(cfg.project_path) && ~isfolder(cfg.project_path)
        warnings{end+1} = 'The selected PHASE project folder does not currently exist.';
    end
end
end
