function recordAtmosphere(workDir,cfg)
%RECORDATMOSPHERE Save the uncorrected and corrected series of a TRAIN run.
%   phase_stamps.recordAtmosphere(WORKDIR, CFG) is called at the end of a
%   run with tropospheric correction. From the same StaMPS products it
%   exports the series without correction ('v-do') and with it ('v-dao'),
%   and saves in files/atmosphere/current.mat:
%     standard, corrected - outputs of phase_stamps.atmosphereSeries;
%     removed             - standard - corrected [mm], the component the
%                           export subtracts;
%     cfg, height         - configuration of the run and PS heights [m].
%   The page and compareAtmosphere read this file.
%
%   See also phase_stamps.compareAtmosphere, phase_stamps.atmosphereSeries.

folder = fullfile(workDir,'files','atmosphere');
if ~isfolder(folder), mkdir(folder); end
standard = phase_stamps.atmosphereSeries(workDir,'v-do',cfg.tropo_method);
corrected = phase_stamps.atmosphereSeries(workDir,'v-dao',cfg.tropo_method);
if ~isequal(standard.days,corrected.days) || ~isequal(standard.lonlat,corrected.lonlat) ...
        || ~isequal(standard.refPs,corrected.refPs)
    error('PHASE:AtmosphereAlignment','Atmospheric exports have different PS, dates or reference.');
end
removed = standard.displacement - corrected.displacement; %#ok<NASGU>
v = load(fullfile(workDir,'psver.mat'));
h = load(fullfile(workDir,sprintf('hgt%d.mat',v.psver)));
height = double(h.hgt(:)); %#ok<NASGU>
save(fullfile(folder,'current.mat'),'standard','corrected','removed','cfg','height','-v7.3');
end
