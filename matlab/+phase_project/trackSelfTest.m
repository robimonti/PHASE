function trackSelfTest()
%TRACKSELFTEST Self-test of projects holding several SAR tracks.
%   phase_project.trackSelfTest() creates a temporary project with one
%   stack, adds a second track and checks the folders, the copied
%   configuration, the active track, the StaMPS dataset tags and that each
%   dataset finds the SNAP export and acquisition times of its own track,
%   also when both tracks have the same master date.
%
%   See also phase_project.addTrack, phase_project.paths.
temporaryRoot = tempname();
mkdir(temporaryRoot);
cleanup = onCleanup(@() rmdir(temporaryRoot,'s'));
root = fullfile(temporaryRoot,'project');
[~,p] = phase_project.create(root,'Track test');
assert(isempty(p.tracks) && isempty(p.track) && strcmp(p.preprocessing,p.preprocessingRoot));

% A project with one stack and one StaMPS dataset, as before tracks.
cfg = phase_preprocessing.defaultConfig();
cfg.master_date = '20200101';
cfg.auto_master = false;
cfg.process_master = false;   % e.g. a run resumed after the master was prepared
cfg.first_step = 3;
cfg.lon_min = 9; cfg.lon_max = 10; cfg.lat_min = 45; cfg.lat_max = 46;
phase_preprocessing.saveConfig(root,cfg);
ascExport = makeExport(p.preprocessing,'20200101','06:01:02');
ascDataset = fullfile(p.stamps,'ASC_20200101_20201231');
mkdir(ascDataset);

% Adding a track keeps the stack in place and tags the old dataset.
track = phase_project.addTrack(root,'S1 descending 168','S1 ascending 117');
assert(strcmp(track.id,'S1-descending-168') && strcmp(track.folder,'TRACK_S1-descending-168'));
p = phase_project.paths(root);
assert(numel(p.tracks) == 2 && strcmp(p.track,track.id));
assert(strcmp(p.tracks(1).id,'S1-ascending-117') && isempty(p.tracks(1).folder));
assert(strcmp(p.preprocessing,fullfile(p.preprocessingRoot,track.folder)) && isfolder(p.preprocessing));
assert(strcmp(phase_preprocessing.dataFolder(root),p.preprocessing));
assert(isfolder(ascExport));
assert(strcmp(phase_project.datasetTrack(ascDataset),'S1-ascending-117'));
[copied,info] = phase_preprocessing.loadConfig(root);
assert(info.exists && copied.auto_master && copied.lon_min == 9 && copied.lat_max == 46);
assert(copied.process_master && copied.first_step == 1, ...
    'A new track must start from step 1 with master preparation.');
active = phase_preprocessing.activeTrack(root);
assert(strcmp(active.id,track.id));

% The second track has its own stack, with the same master date.
dscExport = makeExport(p.preprocessing,'20200101','17:30:40');
dscDataset = fullfile(p.stamps,'DSC_S1-descending-168_20200101_20201231');
mkdir(dscDataset);
phase_project.writeJson(fullfile(dscDataset,'phase_track.json'),struct('id',track.id,'name',track.name));
assert(strcmp(phase_stamps.exportPath(root,'20200101','S1-ascending-117'),ascExport));
assert(strcmp(phase_stamps.exportPath(root,'20200101',track.id),dscExport));
assert(strcmp(phase_stamps.exportPath(root,'20200101'),dscExport)); % active track first

% Only the PASS attribute determines orbit, even with ascending-node text.
product = fullfile(p.preprocessing,'descending.dim');
writeText(product,'<note>ascending node</note><MDATTR name="PASS" type="ascii">DESCENDING</MDATTR>');
assert(strcmp(phase_preprocessing.datasetName(product,struct('id','DSC-S1'),'Jan20','Dec20'), ...
    'DSC_S1_Jan20_Dec20'));
activeDatasets = phase_project.activeDatasets(p);
assert(isequal({activeDatasets.name},{'DSC_S1-descending-168_20200101_20201231'}));

% Dataset metadata, rather than a folder prefix, controls model input.
for name = {ascDataset,dscDataset}
    [~,dataset] = fileparts(name{1});
    folder = fullfile(p.exports,dataset);
    mkdir(folder);
    writeText(fullfile(folder,'series.csv'),'point,lon,lat,vel,2024-01-03\ndays,,,,2\n');
    phase_project.writeJson(fullfile(folder,'series_series.json'), ...
        struct('quantity','line-of-sight displacement'));
    writeText(fullfile(folder,'series_geometry.csv'),'point,heading');
end
[latest,source] = phase_model.projectInput(root);
assert(contains(source,'DSC_S1') && endsWith(latest,'series.csv'));
assert(phase_model.exportDate(latest)==datetime(2024,1,1));
assert(phase_project.orbitDirection(190)=="descending");

% Each StaMPS dataset reads its own stack.
[ascCfg,fields] = phase_stamps.autoDetectConfig(phase_stamps.defaultConfig(),ascDataset);
assert(strcmp(ascCfg.project_track,'S1-ascending-117') && ismember('project_track',fields));
assert(strcmp(phase_stamps.preprocessingFolder(ascCfg),p.preprocessingRoot));
dscCfg = phase_stamps.autoDetectConfig(phase_stamps.defaultConfig(),dscDataset);
assert(strcmp(dscCfg.project_track,track.id));
assert(strcmp(phase_stamps.preprocessingFolder(dscCfg),dscExport(1:end-numel('/INSAR_20200101'))));
ascTime = phase_stamps.acquisitionTimes(ascCfg,datenum(2020,1,1)); %#ok<DATNM> % its API takes datenum
dscTime = phase_stamps.acquisitionTimes(dscCfg,datenum(2020,1,1)); %#ok<DATNM>
assert(contains(ascTime{1},'06:01:02') && contains(dscTime{1},'17:30:40'));

% Selecting and renaming tracks.
phase_project.selectTrack(root,'S1-ascending-117');
assert(strcmp(phase_preprocessing.dataFolder(root),p.preprocessingRoot));
[original,info] = phase_preprocessing.loadConfig(root);
assert(info.exists && ~original.auto_master);
phase_project.renameTrack(root,'S1-ascending-117','Sentinel-1 ascending 117');
p = phase_project.paths(root);
assert(strcmp(p.tracks(1).name,'Sentinel-1 ascending 117') && strcmp(p.track,'S1-ascending-117'));
mustFail(@() phase_project.addTrack(root,'sentinel-1 ascending 117'),'PHASE:TrackExists');
mustFail(@() phase_project.selectTrack(root,'missing'),'PHASE:TrackUnknown');
mustFail(@() phase_project.paths(root,'missing'),'PHASE:TrackUnknown');
third = phase_project.addTrack(root,'S1 descending 168 (2)');
assert(strcmp(third.id,'S1-descending-168-2'));

% A finished stack of any track counts in the workflow status.
status = phase_project.workflowStatus(root);
assert(status.preprocessing);
fprintf('PHASE multi-track project self-test passed.\n');
end

function folder = makeExport(stack, masterDate, clock)
%MAKEEXPORT Minimal SNAP export and master product of one stack.
folder = fullfile(stack,['INSAR_' masterDate]);
mkdir(fullfile(folder,'diff0')); mkdir(fullfile(folder,'geo'));
writeText(fullfile(folder,'diff0',[masterDate '_20200113.diff.par']),'heading: 190.0\n');
writeText(fullfile(folder,'geo',[masterDate '.lon']),'x');
master = fullfile(stack,'master');
mkdir(master);
when = datetime(masterDate,'InputFormat','yyyyMMdd');
writeText(fullfile(master,['S1_' masterDate '_split.dim']), ...
    ['<MDATTR name="first_line_time" type="utc">' ...
     upper(char(when,'dd-MMM-yyyy')) ' ' clock '.000000</MDATTR>\n']);
end

function writeText(file, text)
fid = fopen(file,'w');
assert(fid > 0);
fprintf(fid,text);
fclose(fid);
end

function mustFail(action, identifier)
try
    action();
catch ME
    assert(strcmp(ME.identifier,identifier),'Expected %s, got %s.',identifier,ME.identifier);
    return
end
error('PHASE:SelfTestFailed','Expected the error %s.',identifier);
end
