function result = selfTest()
%SELFTEST Self-test of the Preprocessing module (SNAP is not run).
%   RESULT = phase_preprocessing.selfTest() checks the configuration
%   round trips (form, file), resume rules, validation, EPSG selection, the
%   gpt resolver and GeoTIFF reprojection, runs cskStackSelfTest and
%   cskBaselinesSelfTest and requires Python 3. RESULT has fields ok,
%   message, python and pythonVersion.

rootDir = tempname; mkdir(rootDir);
cleanup = onCleanup(@() rmdir(rootDir, 's')); %#ok<NASGU>
cfg = phase_preprocessing.defaultConfig();
ui = phase_preprocessing.configToUi(cfg);
roundTrip = phase_preprocessing.uiToConfig(ui, cfg);
assert(phase_preprocessing.configsEqual(cfg, roundTrip));
resumeUi = ui;
resumeUi.first_step = 3;
resumeUi.process_master = true;
resumeCfg = phase_preprocessing.uiToConfig(resumeUi, cfg);
assert(~resumeCfg.process_master, ...
    'Master processing was not disabled when resuming from slave step 3.');
[resumeErrors, resumeWarnings] = ...
    phase_preprocessing.validateConfig(resumeCfg, false);
assert(isempty(resumeErrors));
assert(any(contains(resumeWarnings, 'master processing is disabled')));
pathValue = phase_preprocessing.saveConfig(rootDir, cfg);
assert(exist(pathValue, 'file') == 2);
[loaded, info] = phase_preprocessing.loadConfig(rootDir);
assert(info.exists);
assert(phase_preprocessing.configsEqual(cfg, loaded));
[errors, ~] = phase_preprocessing.validateConfig(cfg, false);
assert(isempty(errors));
assert(phase_preprocessing.estimateEpsg(9.8,45.0,10.2,45.4) == 32632);
assert(phase_preprocessing.estimateEpsg(17.8,-34.2,18.8,-33.7) == 32734);
assert(phase_preprocessing.estimateEpsg(-45,84.5,-40,86) == 3413);
selfTestGptResolver(rootDir);
selfTestReprojection(rootDir);
phase_preprocessing.cskStackSelfTest();
phase_preprocessing.cskBaselinesSelfTest();
[pythonExecutable, pythonInfo] = phase_preprocessing.resolvePython(cfg.python);
assert(startsWith(pythonInfo.version, '3.'));
selfTestDownloadManifest(rootDir,pythonExecutable);
selfTestRunClock(rootDir);
selfTestStackUpdate(rootDir);
selfTestFrameSelection(rootDir);
selfTestSentinelSplit(rootDir,pythonExecutable);
selfTestPsiQualityGrid(pythonExecutable);
result = struct('ok', true, ...
    'message', 'PHASE preprocessing configuration and reprojection self-test passed.', ...
    'python', pythonExecutable, 'pythonVersion', pythonInfo.version);
disp(result.message);
fprintf('Python %s: %s\n', pythonInfo.version, pythonExecutable);
end

function selfTestFrameSelection(rootDir)
%SELFTESTFRAMESELECTION One frame, or two consecutive ones on every date.
item = @(date,time,frame,path) struct('date',date,'time',time,'frameNumber',frame, ...
    'pathNumber',path,'direction','ASCENDING');
first = [item('2025-01-30','16:23:50',113,29) item('2025-02-11','16:23:49',113,29)];
second = [item('2025-01-30','16:24:15',118,29) item('2025-02-11','16:24:14',118,29)];
assert(isequal(phase_preprocessing.checkSelection(first),113));
assert(isequal(phase_preprocessing.checkSelection([first second]),[113 118]));
rejected([first second(1)],'2025-02-11');
rejected([first(1) second(2)],'2025-01-30, 2025-02-11');
rejected([first item('2025-01-30','16:24:40',123,29) item('2025-02-11','16:24:39',123,29)],'not consecutive');
rejected([first second item('2025-01-30','16:24:40',123,29)],'113 118 123');
rejected([first first(1)],'more than one');
rejected([first item('2025-01-30','16:23:50',113,102)],'29 102');

% The update searches for both frames of the stack.
folder = fullfile(rootDir,'frames','PHASE_Preprocessing');
context = phase_preprocessing.sentinelUpdateContext(fileparts(folder));
assert(~context.available && isempty(context.referenceZips));
mkdir(fullfile(folder,'master')); mkdir(fullfile(folder,'slaves','20250211'));
scene = @(date,time) sprintf('S1A_IW_SLC__1SDV_%sT%s_%sT162500_057663_071AB8_0001.zip',date,time,date);
files = {fullfile(folder,'master',scene('20250130','162350')), ...
    fullfile(folder,'master',scene('20250130','162415')), ...
    fullfile(folder,'slaves','20250211',scene('20250211','162349'))};
for k = 1:numel(files), fclose(fopen(files{k},'w')); end
context = phase_preprocessing.sentinelUpdateContext(fileparts(folder));
assert(strcmp(context.latestDate,'20250211') && isequal(context.referenceZips,files(1:2)));

    function rejected(products,text)
        %REJECTED The selection is refused with TEXT in the message.
        message = '';
        try, phase_preprocessing.checkSelection(products); catch ME, message = ME.message; end
        assert(contains(message,text),'Expected "%s" in "%s".',text,message);
    end
end

function selfTestStackUpdate(rootDir)
%SELFTESTSTACKUPDATE Which images extend a stack, with which settings.
root = fullfile(rootDir,'stack'); data = fullfile(root,'PHASE_Preprocessing');
cfg = phase_preprocessing.defaultConfig(); cfg.polarisation = 'VH'; cfg.auto_epsg = true;
status = phase_preprocessing.stackStatus(root,cfg);
assert(~status.exists && ~status.canUpdate && ~isempty(status.blocker));

scene = @(date) sprintf('S1A_IW_SLC__1SDV_%sT171405_%sT171433_009388_012AC0_8037',date,date);
attributes = ['<MDATTR name="PASS" type="ascii">ASCENDING</MDATTR>' newline ...
    '<MDATTR name="REL_ORBIT" type="int32">15</MDATTR>'];
write(fullfile(data,'master',[scene('20210106') '_split_IW2_Orb.dim']),attributes);
write(fullfile(data,'snap2stamps','bin','project.conf'),sprintf('%s\n','POLARISATION=VV', ...
    'DEMNAME=SRTM 3Sec','LONMIN=9.4','LATMIN=45.2','LONMAX=9.5','LATMAX=45.3'));
for date = {'20201225','20210118'}
    pair = ['20210106_' date{1}];
    write(fullfile(data,'coreg',[pair '.dim']),attributes); write(fullfile(data,'ifg',[pair '.dim']),'');
    write(fullfile(data,'INSAR_20210106','diff0',[pair '.diff']),'');
    write(fullfile(data,'lia',[pair '_lia_TC.tif']),'');
end
write(fullfile(data,'intensity','AverageIntensity_TC.tif'),'');
mkdir(fullfile(root,'ASC_Dec20_Jan21'));
mkdir(fullfile(data,'slaves'));
image(scene('20210130'),15,[9 45 10 46]);
image(scene('20210211'),15,[20 45 21 46]);
image(scene('20210217'),168,[9 45 10 46]);
image(scene('20210118'),15,[9 45 10 46]);
write(fullfile(data,'slaves',[scene('20210223') '.zip']),'damaged');
write(fullfile(data,'slaves','20201225',[scene('20201225') '.zip']),'processed source');

status = phase_preprocessing.stackStatus(root,cfg);
assert(status.canUpdate && status.track == 15 && strcmp(status.master,'20210106'));
assert(isequal(status.dates,{'20201225','20210106','20210118'}));
assert(isequal(status.newDates,{'20210130'}) && status.finishStep == 0,status.finishReason);
reasons = {status.images.status};
assert(isequal({status.images.date},{'20210118','20210130','20210211','20210217','20210223'}));
assert(strcmp(reasons{1},'Already in the stack') && contains(reasons{3},'AOI'));
assert(contains(reasons{4},'168') && contains(reasons{5},'Damaged'));
assert(strcmp(status.dataset,'ASC_Dec20_Jan21') && status.nextDatasetExists);

% The stack decides the settings, whatever the form shows.
used = phase_preprocessing.updateConfig(cfg,status);
assert(strcmp(used.polarisation,'VV') && strcmp(used.dem_name,'SRTM 3Sec'));
assert(used.lon_min == 9.4 && used.generate_lia && ~used.generate_coherence);
assert(used.update_processed_data && ~used.process_master && used.first_step == 1);

% During the run the engine sees only the new image; afterwards all is back.
engine = phase_preprocessing.ProcessingEngine(root,phase_model.projectRoot());
engine.UpdateSkip = {status.images(~strcmp(reasons,'new')).path};
dates = engine.getSENRootZipDates(data); assert(isequal(dates,{'20210130'}));
before = listing(data);
engine.isolateSENUpdateWorkspace(data,dates);
visible = dir(fullfile(data,'slaves','**','*.zip'));
assert(isscalar(visible) && contains(visible.name,'20210130'));
assert(isempty(dir(fullfile(data,'coreg','*.dim'))));
status = phase_preprocessing.stackStatus(root,cfg);
assert(status.interrupted && ~status.canUpdate);
assert(phase_preprocessing.restoreHiddenStack(data) > 0);
assert(isequal(listing(data),before) && ~isfolder(fullfile(data,'_update_hidden')));
% The end of a normal update also leaves no temporary folder behind.
hidden = engine.isolateSENUpdateWorkspace(data,dates); engine.restoreSENUpdateWorkspace(hidden);
assert(isequal(listing(data),before) && ~isfolder(fullfile(data,'_update_hidden')));

% A run that failed on the LIA rasters is finished, not started again.
delete(fullfile(data,'lia','20210106_20210118_lia_TC.tif'));
status = phase_preprocessing.stackStatus(root,cfg); assert(status.finishStep == 6);
used = phase_preprocessing.updateConfig(cfg,status,true);
assert(used.first_step == 6 && ~used.update_processed_data);
% Without the coregistered products an update would process everything again.
rmdir(fullfile(data,'coreg'),'s');
status = phase_preprocessing.stackStatus(root,cfg);
assert(status.exists && ~status.canUpdate && contains(status.blocker,'removed'));

    function image(name,track,box)
        %IMAGE Synthetic Sentinel-1 ZIP: only the manifest is needed.
        folder = fullfile(root,'safe',[name '.SAFE']);
        corners = sprintf('%g,%g ',box([2 1 2 3 4 3 4 1]));
        write(fullfile(folder,'manifest.safe'),sprintf(['<safe:relativeOrbitNumber type="start">%d</x>' ...
            '<s1:pass>ASCENDING</s1:pass><s1sarl1:transmitterReceiverPolarisation>VV</x>' ...
            '<gml:coordinates>%s</gml:coordinates>'],track,corners));
        zip(fullfile(data,'slaves',[name '.zip']),[name '.SAFE'],fullfile(root,'safe'));
    end

    function names = listing(folder)
        %LISTING Files below FOLDER.
        files = dir(fullfile(folder,'**','*')); files = files(~[files.isdir]);
        names = sort(fullfile({files.folder},{files.name}));
    end

    function write(file,text)
        %WRITE Text file, creating its folder.
        if ~isfolder(fileparts(file)), mkdir(fileparts(file)); end
        fid = fopen(file,'w'); fwrite(fid,text); fclose(fid);
    end
end

function selfTestSentinelSplit(rootDir,pythonExecutable)
%SELFTESTSENTINELSPLIT A subswath outside the AOI is not an error; the rest is.
folder = fullfile(rootDir,'sentinel_split'); mkdir(folder);
script = fullfile(phase_model.projectRoot(),'python','scripts','selftest_sentinel_split.py');
[status,output] = system(sprintf('"%s" "%s" "%s"',pythonExecutable,script,folder));
assert(status == 0,'%s',output);
end

function selfTestPsiQualityGrid(pythonExecutable)
%SELFTESTPSIQUALITYGRID Sea pixels do not stop the terrain screening.
script = fullfile(phase_model.projectRoot(),'python','scripts','selftest_psi_quality.py');
[status,output] = system(sprintf('"%s" "%s"',pythonExecutable,script));
assert(status == 0,'%s',output);
end

function selfTestRunClock(rootDir)
%SELFTESTRUNCLOCK The true remaining time lies in the range shown.
%   Simulated run of 10 images with realistic, very different steps.
files = {fullfile(rootDir,'clock','step_times.json'),fullfile(rootDir,'clock','computer.json')};
seconds = [0 40 240 14 1 15]; total = 10*sum(seconds);
elapsed = 0; clock = phase_preprocessing.RunClock('SEN',1,6,10,files{:},@currentTime);
assert(isempty(clock.remaining()),'Without any measure the time is unknown.');
simulate(true);
assert(isfile(files{1}) && isfile(files{2}));
% A second run knows the durations before its first image. It is 30 % slower.
seconds = 1.3*seconds; total = 10*sum(seconds);
elapsed = 0; clock = phase_preprocessing.RunClock('SEN',1,6,10,files{:},@currentTime);
limits = clock.remaining(); assert(limits(1) <= total && total <= limits(2));
simulate(false);
% Resuming from the export must not count the earlier steps.
elapsed = 0; clock = phase_preprocessing.RunClock('SEN',4,5,10,files{:},@currentTime);
limits = clock.remaining(); assert(limits(2) < 60*10);

    function value = currentTime(), value = elapsed; end

    function simulate(firstRun)
        for step = 2:6
            clock.beginStep(step,10);
            if step == 5, check(step,firstRun); elapsed = elapsed+10*seconds(5); continue; end
            for image = 1:10
                clock.beginItem(image); check(step,firstRun);
                elapsed = elapsed+0.5*seconds(step); check(step,firstRun); elapsed = elapsed+0.5*seconds(step);
            end
        end
        clock.finish(); assert(abs(elapsed-total) < 1e-6);
    end

    function check(step,firstRun)
        limits = clock.remaining();
        if isempty(limits), assert(firstRun && step == 2 && elapsed <= seconds(2)); return; end
        left = total-elapsed;
        assert(limits(1) <= left+1 && left <= limits(2)+1, ...
            'Step %d: %.0f s left, range %.0f-%.0f s.',step,left,limits(1),limits(2));
    end
end

function selfTestGptResolver(rootDir)
%SELFTESTGPTRESOLVER Check that a bin/gpt path resolves to gpt.exe.
folder = fullfile(rootDir,'snap','bin');
mkdir(folder);
pathValue = fullfile(folder,'gpt.exe');
fileId = fopen(pathValue,'w');
assert(fileId ~= -1);
fclose(fileId);
[resolved,info] = phase_preprocessing.resolveGpt(fullfile(folder,'gpt'));
assert(info.exists);
assert(endsWith(lower(resolved),'gpt.exe'));
end

function selfTestReprojection(rootDir)
%SELFTESTREPROJECTION Check reprojection of a geographic GeoTIFF to UTM.
pathValue = fullfile(rootDir,'reprojection_test.tif');
source = single(peaks(24));
sourceRef = georefcells([45.0 45.2],[9.8 10.2],size(source), ...
    'ColumnsStartFrom','north');
geotiffwrite(pathValue,source,sourceRef,'CoordRefSysCode',4326);
phase_preprocessing.reprojectGeoTiff(pathValue,32632);
[warped,projectedRef] = readgeoraster(pathValue);
assert(isprop(projectedRef,'XWorldLimits'));
assert(~isempty(projectedRef.ProjectedCRS));
assert(isequal(projectedRef.ProjectedCRS,projcrs(32632)));
assert(any(isfinite(warped(:))));

% LIA products: SNAP writes two bands and only the second one is kept. A
% stack update meets the files of earlier runs again and must accept them.
liaPath = fullfile(rootDir,'lia_test.tif');
geotiffwrite(liaPath,cat(3,source,35+0*source),sourceRef,'CoordRefSysCode',4326);
phase_preprocessing.reprojectGeoTiff(liaPath,32632,2);
first = readgeoraster(liaPath);
assert(size(first,3) == 1 && abs(median(first(:),'omitnan')-35) < 1e-3);
phase_preprocessing.reprojectGeoTiff(liaPath,32632,2);
assert(isequaln(first,readgeoraster(liaPath)));
% A band that SNAP really failed to write is still an error.
geotiffwrite(liaPath,source,sourceRef,'CoordRefSysCode',4326);
try
    phase_preprocessing.reprojectGeoTiff(liaPath,32632,2);
    error('PHASE:SelfTest','A missing LIA band was accepted.');
catch ME
    assert(strcmp(ME.identifier,'PHASE:MissingRasterBand'),ME.message);
end
end

function selfTestDownloadManifest(rootDir,pythonExecutable)
%SELFTESTDOWNLOADMANIFEST Check that manifests of one and two images are read.
%   jsonencode writes a one-element struct array as an object, not as a list.
scripts = fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))),'python','scripts');
assert(isfolder(scripts));
reader = fullfile(rootDir,'read_manifest.py');
writeText(reader,strjoin({'import json, sys','sys.path.insert(0, sys.argv[1])', ...
    'import phase_download_manager as manager', ...
    'with open(sys.argv[2], encoding="utf-8") as stream:', ...
    '    raw = json.load(stream)["files"]', ...
    'print("ENTRIES=" + ",".join(e["name"] for e in manager.normalize_entries(raw)))'},newline));
entries = struct('name',{'A.zip','B.zip'}, ...
    'url',{'https://example.org/A.zip','https://example.org/B.zip'},'sizeBytes',{1,2});
expected = {'ENTRIES=A.zip','ENTRIES=A.zip,B.zip'};
for count = 1:2
    manifest = fullfile(rootDir,sprintf('manifest_%d.json',count));
    writeText(manifest,jsonencode(struct('files',{entries(1:count)}),'PrettyPrint',true));
    [status,output] = system(sprintf('"%s" "%s" "%s" "%s"', ...
        pythonExecutable,reader,scripts,manifest));
    lines = strtrim(splitlines(string(output)));
    assert(status==0 && any(lines==expected{count}), ...
        'A download manifest with %d image(s) was not read: %s',count,output);
end
end

function writeText(pathValue,text)
%WRITETEXT Write TEXT to a UTF-8 file.
fileId = fopen(pathValue,'w','n','UTF-8');
assert(fileId ~= -1);
fwrite(fileId,text,'char');
fclose(fileId);
end
