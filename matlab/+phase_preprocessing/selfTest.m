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
result = struct('ok', true, ...
    'message', 'PHASE preprocessing configuration and reprojection self-test passed.', ...
    'python', pythonExecutable, 'pythonVersion', pythonInfo.version);
disp(result.message);
fprintf('Python %s: %s\n', pythonInfo.version, pythonExecutable);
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
