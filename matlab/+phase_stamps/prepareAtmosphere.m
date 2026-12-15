function prepareAtmosphere(workDir,cfg)
%PREPAREATMOSPHERE Configure TRAIN linear masks, or compute ERA5 TCA.
previous=pwd;cleanup=onCleanup(@()cd(previous));cd(workDir); %#ok<NASGU>
v=load('psver.mat');ps=load(sprintf('ps%d.mat',v.psver));
h=load(sprintf('hgt%d.mat',v.psver));
areas=phase_stamps.atmosphereAreas(cfg,ps.lonlat,h.hgt);
for k=1:numel(areas.warnings),fprintf('Atmosphere: %s\n',areas.warnings{k});end
switch cfg.tropo_method
    case 'a_linear'
        phase_stamps.configureTrain(workDir,cfg,v.psver);
        setparm_aps('non_defo_flag','n');
        if ~isempty(cfg.atmosphere_estimation_polygon)
            poly=cfg.atmosphere_estimation_polygon;save('non_defo.mat','poly');
            setparm_aps('non_defo_flag','y');
        end
        aps_linear;
    case 'a_era5'
        era5(workDir,cfg,ps,h.hgt,v.psver);
end
end

function era5(workDir,cfg,ps,height,version)
root=phase_project.installationRoot();
python=phase_preprocessing.resolvePython(getenv('PHASE_PYTHON'));
probe=fullfile(root,'python','snap2stamps','bin','phase_python_dependencies.py');
[status,out]=system(sprintf('"%s" "%s" --ensure --era5 2>&1',python,probe));
if status~=0,error('PHASE:ERA5Dependencies','ERA5 Python dependencies unavailable: %s',out);end
folder=fullfile(workDir,'files','atmosphere');if ~isfolder(folder),mkdir(folder);end
lon=double(ps.lonlat(:,1));lat=double(ps.lonlat(:,2));height=double(height(:));
angleFile=fullfile(workDir,sprintf('la%d.mat',version));
if ~isfile(angleFile),error('PHASE:ERA5Geometry','Per-PS incidence geometry is missing: %s',angleFile);end
if ~isfield(ps,'mean_incidence')
    error('PHASE:ERA5Geometry','ERA5 needs SNAP/GAMMA incidence angles, not unconverted satellite look angles.');
end
angle=load(angleFile,'la');incidenceDeg=rad2deg(double(angle.la(:)));
if strcmpi(cfg.small_baseline_flag,'y')
    pairs=double(ps.ifgday_ix);tca=sprintf('tca_sb%d.mat',version);
else
    pairs=[repmat(ps.master_ix,numel(ps.day),1) (1:numel(ps.day))'];
    tca=sprintf('tca%d.mat',version);
end
geometry=fullfile(folder,'era5_geometry.mat');save(geometry,'lon','lat','height','incidenceDeg','pairs','-v7');
[times,sources]=phase_stamps.acquisitionTimes(cfg,ps.day);
cache=cfg.era5_cache;if isempty(cache),cache=fullfile(prefdir,'PHASE','era5');end
request=struct('geometry',geometry,'output',fullfile(workDir,tca), ...
    'wavelengthM',cfg.lambda,'acquisitionUtc',{times},'timeSources',{sources},'cache',cache);
requestFile=fullfile(folder,'era5_request.json');phase_project.writeJson(requestFile,request);
script=fullfile(root,'python','atmosphere','era5.py');
[status,out]=system(sprintf('"%s" "%s" --request "%s" 2>&1',python,script,requestFile));
fprintf('%s\n',out);
if status~=0,error('PHASE:ERA5Failed','%s',strtrim(out));end
copyfile(fullfile(workDir,strrep(tca,'.mat','.json')),fullfile(folder,'era5_provenance.json'),'f');
end
