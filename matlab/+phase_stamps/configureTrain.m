function configureTrain(workDir,cfg,version)
%CONFIGURETRAIN Bind TRAIN defaults to authoritative PHASE metadata and inputs.
% Seeding metadata avoids TRAIN's obsolete shell-based UTC/master discovery.
previous=pwd;cleanup=onCleanup(@()cd(previous));cd(workDir); %#ok<NASGU>
parms=struct();path=fullfile(workDir,'parms_aps.mat');
if isfile(path),parms=load(path);end
parms.lambda=cfg.lambda;parms.heading=cfg.heading;parms.UTC_sat=cfg.utc_time;
parms.look_angle=fullfile(workDir,sprintf('la%d.mat',version));
parms.stamps_processed='y';
phase='phuw';if strcmpi(cfg.small_baseline_flag,'y'),phase='phuw_sb';end
parms.phuw_matfile=fullfile(workDir,sprintf('%s%d.mat',phase,version));
parms.ll_matfile=fullfile(workDir,sprintf('ps%d.mat',version));
parms.hgt_matfile=fullfile(workDir,sprintf('hgt%d.mat',version));
parms.bperp_matfile=parms.ll_matfile;
save(path,'-struct','parms','-v7');
parms_default_aps;
end
