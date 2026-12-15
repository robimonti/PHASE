function prepareAtmosphere(workDir,cfg)
%PREPAREATMOSPHERE Prepare the tropospheric phase used by StaMPS step 7.
%   phase_stamps.prepareAtmosphere(WORKDIR, CFG) runs in the StaMPS folder
%   WORKDIR after the uncorrected unwrapping (step 6) and before step 7:
%     a_linear - TRAIN's phase/height regression (aps_linear). When
%                CFG.atmosphere_estimation_polygon is set, only the PS
%                inside it are used for the fit (non_defo.mat).
%     a_era5   - ERA5 delays computed by python/atmosphere/era5.py with
%                PyAPS, written as TRAIN's tca*.mat (see local function).
%   GACOS (a_gacos) is prepared by TRAIN itself and needs nothing here.
%
%   Warnings about the estimation/evaluation areas (see
%   phase_stamps.atmosphereAreas) are printed to the processing log.
%
%   See also phase_stamps.runProcessing, phase_stamps.atmosphereAreas,
%   phase_stamps.configureTrain.

previous = pwd;
cleanup = onCleanup(@()cd(previous)); %#ok<NASGU>
cd(workDir);

v = load('psver.mat');
ps = load(sprintf('ps%d.mat',v.psver));
h = load(sprintf('hgt%d.mat',v.psver));
areas = phase_stamps.atmosphereAreas(cfg,ps.lonlat,h.hgt);
for k = 1:numel(areas.warnings)
    fprintf('Atmosphere: %s\n',areas.warnings{k});
end

switch cfg.tropo_method
    case 'a_linear'
        phase_stamps.configureTrain(workDir,cfg,v.psver);
        % TRAIN reads the stable area from non_defo.mat (variable poly).
        setparm_aps('non_defo_flag','n');
        if ~isempty(cfg.atmosphere_estimation_polygon)
            poly = cfg.atmosphere_estimation_polygon; %#ok<NASGU>
            save('non_defo.mat','poly');
            setparm_aps('non_defo_flag','y');
        end
        aps_linear;
    case 'a_era5'
        era5(workDir,cfg,ps,h.hgt,v.psver);
end
end

function era5(workDir,cfg,ps,height,version)
%ERA5 Write TRAIN's tca file from ERA5 delays at each PS.
%   Exchanges data with era5.py through two files in files/atmosphere:
%   era5_geometry.mat (PS position, height, incidence, interferogram
%   pairs) and era5_request.json (acquisition UTC times, wavelength, cache
%   folder, output path). era5.py writes tca*.mat in the StaMPS folder and
%   a provenance JSON next to it, copied to files/atmosphere.
phase_stamps.ensureEra5Dependencies();
folder = fullfile(workDir,'files','atmosphere');
if ~isfolder(folder), mkdir(folder); end

% Geometry at each PS. The incidence comes from la*.mat, which holds the
% incidence angle only for SNAP/GAMMA inputs (ps.mean_incidence present).
lon = double(ps.lonlat(:,1)); %#ok<NASGU>
lat = double(ps.lonlat(:,2)); %#ok<NASGU>
height = double(height(:)); %#ok<NASGU>
angleFile = fullfile(workDir,sprintf('la%d.mat',version));
if ~isfile(angleFile)
    error('PHASE:ERA5Geometry','Per-PS incidence geometry is missing: %s',angleFile);
end
if ~isfield(ps,'mean_incidence')
    error('PHASE:ERA5Geometry','ERA5 needs SNAP/GAMMA incidence angles, not unconverted satellite look angles.');
end
angle = load(angleFile,'la');
incidenceDeg = rad2deg(double(angle.la(:))); %#ok<NASGU>

% Interferogram pairs [master slave] as 1-based acquisition indices, and
% the TRAIN file name step 7 reads.
if strcmpi(cfg.small_baseline_flag,'y')
    pairs = double(ps.ifgday_ix); %#ok<NASGU>
    tca = sprintf('tca_sb%d.mat',version);
else
    pairs = [repmat(ps.master_ix,numel(ps.day),1) (1:numel(ps.day))']; %#ok<NASGU>
    tca = sprintf('tca%d.mat',version);
end
geometry = fullfile(folder,'era5_geometry.mat');
save(geometry,'lon','lat','height','incidenceDeg','pairs','-v7');

% Request: UTC time of each acquisition and where to cache ERA5 files.
[times,sources] = phase_stamps.acquisitionTimes(cfg,ps.day);
cache = cfg.era5_cache;
if isempty(cache), cache = fullfile(prefdir,'PHASE','era5'); end
request = struct('geometry',geometry,'output',fullfile(workDir,tca), ...
    'wavelengthM',cfg.lambda,'acquisitionUtc',{times},'timeSources',{sources},'cache',cache);
requestFile = fullfile(folder,'era5_request.json');
phase_project.writeJson(requestFile,request);

python = phase_preprocessing.resolvePython(getenv('PHASE_PYTHON'));
script = fullfile(phase_project.installationRoot(),'python','atmosphere','era5.py');
[status,output] = system(sprintf('"%s" "%s" --request "%s" 2>&1',python,script,requestFile));
fprintf('%s\n',output);
if status ~= 0
    error('PHASE:ERA5Failed','%s',strtrim(output));
end
copyfile(fullfile(workDir,strrep(tca,'.mat','.json')),fullfile(folder,'era5_provenance.json'),'f');
end
