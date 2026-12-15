function cfg = defaultConfig()
%DEFAULTCONFIG Default StaMPS configuration.
%   CFG = phase_stamps.defaultConfig() returns one field per variable
%   of input_StaMPS.mat, with the PHASE defaults. As in the PHASE 6 file,
%   several switches use 0 for "on" (e.g. stamps_preparation, train_flag).
%
%   See also phase_stamps.schema, phase_stamps.loadConfig.

cfg = struct();
cfg.stamps_preparation = 0;
cfg.psi_area_mode = 'full';
cfg.psi_polygon = zeros(0,2);
cfg.psi_source_dataset = ''; % Internal sibling dataset identity; never a source path.
cfg.installation_folder = '';
cfg.project_path = '';
cfg.amplitude_threshold = 0.40;
cfg.master_date = '20200305';
cfg.export_name = 'filename';
cfg.time_span = 0;
cfg.weed_time_win = 730;
cfg.unwrap_time_win = 730;
cfg.scn_time_win = 365;
cfg.year_0 = 2019;
cfg.month_0 = 7;
cfg.day_0 = 9;
cfg.utc_time = '10:30';
cfg.train_flag = 0;
cfg.stamps_first_step = '1';
cfg.stamps_last_step = '7';
cfg.n_cores = 4;
cfg.heading = 346.18;
cfg.lambda = 0.055465763;
cfg.max_topo_err = 16;
cfg.filter_grid_size = 40;
cfg.filter_weighting = 'P-square';
cfg.gamma_max_iterations = 7;
cfg.gamma_change_convergence = 0.0050;
cfg.gamma_stdev_reject = 0;
cfg.quick_est_gamma_flag = 'y';
cfg.small_baseline_flag = 'n';
cfg.clap_win = 16;
cfg.clap_alpha = 1;
cfg.clap_beta = 0.3000;
cfg.clap_low_pass_wavelength = 800;
cfg.select_method = 'PERCENT';
cfg.percent_rand = 1;
cfg.density_rand = 25;
cfg.weed_standard_dev = 1;
cfg.weed_neighbours = 'y';
cfg.weed_zero_elevation = 'n';
cfg.weed_max_noise = Inf;
cfg.merge_resample_size = 0;
cfg.merge_standard_dev = Inf;
cfg.unwrap_grid_size = 20;
cfg.unwrap_gold_n_win = 16;
cfg.unwrap_method = '3D';
cfg.unwrap_gold_alpha = 0.8;
cfg.unwrap_alpha = 8;
cfg.unwrap_spatial_cost_func_flag = 'n';
cfg.unwrap_prefilter_flag = 'y';
cfg.unwrap_patch_phase = 'n';
cfg.unwrap_la_error_flag = 'y';
cfg.unwrap_hold_good_values = 'y';
cfg.subtr_tropo = 'y';
cfg.tropo_method = 'a_gacos';
% Atmospheric assessment (7.5). The controlled comparison copies the
% step-5 inputs and can re-run StaMPS 6-8: off unless the user asks for it.
cfg.atmosphere_comparison = false;
cfg.atmosphere_estimation_polygon = zeros(0,2); % [lon lat] vertices; empty = whole AOI
cfg.atmosphere_validation_polygon = zeros(0,2); % [lon lat] vertices; empty = no evaluation
cfg.era5_cache = ''; % Empty: per-user ERA5 cache, outside the project.

cfg.select_reest_gamma_flag = 'y';
cfg.drop_ifg_index = '[]';
cfg.scla_deramp = 'y';
cfg.scla_method = 'L2';
cfg.scla_drop_index = '[]';
cfg.scn_wavelength = 50;
cfg.scn_kriging_flag = 'n';
cfg.ref_centre_lonlat = [0.0 0.0];
cfg.ref_radius = 0;
cfg.ref_velocity = 0;
cfg.plot_s = 15;
cfg.ref_centre_lonlat_w = [0.0 0.0];
cfg.ref_radius_w = 0;
cfg.ph_output = 'unwrapped';
cfg.export_atmosphere = 'corrected';
end
