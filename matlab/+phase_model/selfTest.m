function result = selfTest()
%SELFTEST Check that the Displacement Modeling runtime is complete.
%   RESULT = phase_model.selfTest() checks that the required files
%   exist (launcher, package, MATLAB functions, geoSplinter binaries, UI),
%   that a configuration survives a save/load round trip and validates, and
%   that the PS extent of a small sample file is estimated correctly.
%   RESULT has fields ok, message and engine.
%
%   See also phase_model.geoSplinterSelfTest,
%   phase_model.scientificSelfTest, phase_model.queryPointsSelfTest.

rootDir = phase_model.projectRoot();
required = {
    fullfile(rootDir, 'matlab', 'PHASE_Model.m')
    fullfile(rootDir, 'matlab', '+phase_model', 'App.m')
    fullfile(rootDir, 'matlab', '+phase_model', 'ProcessingEngine.m')
    fullfile(rootDir, 'matlab', '+phase_model', 'applyConfigToEngine.m')
    fullfile(rootDir, 'matlab', '+phase_model', 'estimatePsBoundingBox.m')
    fullfile(rootDir, 'matlab', '+phase_model', 'readAoiShapefile.m')
    fullfile(rootDir, 'matlab', '+phase_model', 'exportFigure.m')
    fullfile(rootDir, 'matlab', '+phase_model', 'throwIfStopped.m')
    fullfile(rootDir, 'matlab', '+phase_model', 'mapBase.m')
    fullfile(rootDir, 'matlab', '+phase_model', 'resolvePythonPath.m')
    fullfile(rootDir, 'matlab', '+phase_model', 'geoSplinterSelfTest.m')
    fullfile(rootDir, 'matlab', 'science', 'runGeoSplinter.m')
    fullfile(rootDir, 'matlab', 'science', 'interp1Unique.m')
    fullfile(rootDir, 'bin', 'geoSplinter', 'windows', 'geoSplinter_analysis.exe')
    fullfile(rootDir, 'bin', 'geoSplinter', 'windows', 'geoSplinter_synthesis.exe')
    fullfile(rootDir, 'matlab', 'science')
    fullfile(rootDir, 'ui', 'images', 'PHASE_logo.png')
    fullfile(rootDir, 'ui', 'model', 'index.html')
    fullfile(rootDir, 'ui', 'model', 'app.js')
    fullfile(rootDir, 'ui', 'model', 'styles.css')
    fullfile(rootDir, 'ui', 'shared', 'map.js')
};

missing = required(~cellfun(@(path) exist(path, 'file') == 2 || ...
    exist(path, 'dir') == 7, required));
if ~isempty(missing)
    error('PHASE_Model:selfTestMissingRuntime', ...
        'Standalone Model runtime is incomplete. Missing: %s', ...
        strjoin(missing, ', '));
end

launcher = fileread(fullfile(rootDir, 'matlab', 'PHASE_Model.m'));
engine = fileread(fullfile(rootDir, 'matlab', '+phase_model', 'ProcessingEngine.m'));
if ~contains(launcher, 'phase_model.App') || ...
        ~contains(engine, 'function run(app)')
    error('PHASE_Model:selfTestInvalidRuntime', ...
        'Standalone Model launcher or processing backend is invalid.');
end

temporaryDir = tempname;
mkdir(temporaryDir);
temporaryCleanup = onCleanup(@() removeTemporary(temporaryDir)); %#ok<NASGU>
config = phase_model.defaultConfig();
config.min_period_days_method = 'manual';
config.min_period_days = 400;
config.flag_AOIbb = true;
config.aoi_polygon_lonlat = [9 45; 9.1 45; 9.2 45.05; 9.1 45.2; 9 45.1; 9 45];
config.lonMinAOI = 9; config.lonMaxAOI = 9.2;
config.latMinAOI = 45; config.latMaxAOI = 45.2;
ui = jsondecode(jsonencode(phase_model.configToUi(config)));
for representation = {config.aoi_polygon_lonlat, reshape(config.aoi_polygon_lonlat.',1,[]), ...
        num2cell(config.aoi_polygon_lonlat,2)}
    ui.aoi_polygon_lonlat = representation{1};
    restored = phase_model.uiToConfig(ui);
    assert(isequal(restored.aoi_polygon_lonlat,config.aoi_polygon_lonlat));
end
phase_model.saveConfig(temporaryDir,restored);
[loaded,info] = phase_model.loadConfig(temporaryDir);
assert(info.exists && phase_model.configsEqual(config,loaded), ...
    'PHASE Model configuration save/load round-trip failed.');
[errors,~] = phase_model.validateConfig(loaded,false);
assert(isempty(errors),'Standalone polygon AOI validation failed.');

samplePath = fullfile(temporaryDir,'sample_ps.xlsx');
sample = [ ...
    NaN NaN NaN NaN 0
    NaN NaN NaN NaN 1
    1 9.0 45.0 0 0
    2 11.0 47.0 0 0];
writematrix(sample,samplePath);
bounds = phase_model.estimatePsBoundingBox(samplePath);
assert(bounds(1) < 9 && bounds(2) > 11 && ...
    bounds(3) < 45 && bounds(4) > 47, ...
    'Full PS extent estimation failed.');

result = struct( ...
    'ok', true, ...
    'message', 'PHASE Model standalone self-test passed.', ...
    'engine', fullfile(rootDir, 'matlab', '+phase_model', 'ProcessingEngine.m'));
fprintf('%s\n', result.message);
end

function removeTemporary(folder)
%REMOVETEMPORARY Delete the temporary folder, ignoring errors.
try
    if isfolder(folder), rmdir(folder,'s'); end
catch
end
end
