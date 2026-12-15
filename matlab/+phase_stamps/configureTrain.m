function configureTrain(workDir,cfg,version)
%CONFIGURETRAIN Write the TRAIN parameters from the PHASE configuration.
%   phase_stamps.configureTrain(WORKDIR, CFG, VERSION) sets in
%   WORKDIR/parms_aps.mat the radar wavelength, heading, UTC time and the
%   StaMPS files of PS version VERSION (unwrapped phase, coordinates,
%   heights, look angles, baselines) that TRAIN reads, then fills the
%   other TRAIN defaults (parms_default_aps). Giving these values avoids
%   TRAIN's own discovery of UTC time and master, which runs shell commands
%   that are not portable.
%
%   See also phase_stamps.prepareAtmosphere, phase_stamps.runProcessing.

previous = pwd;
cleanup = onCleanup(@()cd(previous)); %#ok<NASGU>
cd(workDir);
parms = struct();
path = fullfile(workDir,'parms_aps.mat');
if isfile(path), parms = load(path); end
parms.lambda = cfg.lambda;
parms.heading = cfg.heading;
parms.UTC_sat = cfg.utc_time;
parms.look_angle = fullfile(workDir,sprintf('la%d.mat',version));
parms.stamps_processed = 'y';
phase = 'phuw';
if strcmpi(cfg.small_baseline_flag,'y'), phase = 'phuw_sb'; end
parms.phuw_matfile = fullfile(workDir,sprintf('%s%d.mat',phase,version));
parms.ll_matfile = fullfile(workDir,sprintf('ps%d.mat',version));
parms.hgt_matfile = fullfile(workDir,sprintf('hgt%d.mat',version));
parms.bperp_matfile = parms.ll_matfile;
save(path,'-struct','parms','-v7');
parms_default_aps;
end
