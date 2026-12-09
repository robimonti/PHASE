function selfTest()
%SELFTEST Self-test of project creation, validation, scanning and import.
%   phase_project.selfTest() builds a fake PHASE 6 workspace in a temporary
%   folder and checks scanning, copy and reference imports, opening of a
%   legacy v1 project and staging of the three module UIs. Run in MATLAB;
%   it errors on the first failed assertion.

testRoot = tempname();
mkdir(testRoot);
cleanup = onCleanup(@() rmdir(testRoot,'s')); %#ok<NASGU>
legacy = fullfile(testRoot,'legacy');
mkdir(fullfile(legacy,'output_001'));
mkdir(fullfile(legacy,'ASC_Jan20_Feb20','EXPORT'));
mkdir(fullfile(legacy,'PHASE_Preprocessing','slaves'));
writeFixture(fullfile(legacy,'output_001','report.xlsx'));
writeFixture(fullfile(legacy,'ASC_Jan20_Feb20','EXPORT','points.csv'));
writeFixture(fullfile(legacy,'PHASE_Preprocessing','slaves','raw.zip'));

% Only final results are inventoried, never raw archives.
inventory = phase_project.scanLegacy(legacy);
assert(numel(inventory.items) == 2);
assert(inventory.modelRuns == 1 && inventory.stampsDatasets == 1);
assert(~contains(strjoin({inventory.items.source},'|'),'raw.zip'));

% Copy import into a new v3 project.
destination = fullfile(testRoot,'new-project');
[project,report] = phase_project.importLegacy(legacy,destination,'Test','copy');
[loaded,p] = phase_project.open(destination);
assert(strcmp(project.id,loaded.id));
assert(strcmp(loaded.name,'Test'));
assert(strcmp(loaded.layout,'phase-project-v3'));
assert(isfile(fullfile(p.root,'README_PROJECT.txt')));
assert(contains(p.results,'03_RESULTS'));
assert(strcmp(p.imports,p.logs));
assert(~isfolder(fullfile(p.root,'95_IMPORTED_RESULTS')));
assert(numel(report.items) == 2);
assert(isfile(fullfile(p.model,'output_001','report.xlsx')));
assert(isfile(fullfile(p.exports,'ASC_Jan20_Feb20','points.csv')));
assert(isfile(fullfile(p.imports,'legacy-import.json')));
assert(isfile(fullfile(legacy,'output_001','report.xlsx')));
assert(strcmp(phase_project.runtime(destination).paths.root,p.root));
copiedResults = phase_project.importedResults(destination);
assert(numel(copiedResults) == 2 && all([copiedResults.exists]));
assert(all([copiedResults.copied]));

% Reference import: results stay in the legacy workspace.
referenceDestination = fullfile(testRoot,'reference-project');
[~,referenceReport] = phase_project.importLegacy( ...
    legacy,referenceDestination,'Reference','reference');
assert(strcmp(referenceReport.mode,'reference'));
referencePaths = phase_project.paths(referenceDestination);
assert(~isfile(fullfile(referencePaths.model,'output_001','report.xlsx')));
referencedResults = phase_project.importedResults(referenceDestination);
assert(numel(referencedResults) == 2 && all([referencedResults.exists]));
assert(~any([referencedResults.copied]));

% Existing v1 projects keep their original folder names.
legacyProjectRoot = fullfile(testRoot,'existing-v1-project');
mkdir(legacyProjectRoot);
phase_project.writeJson(fullfile(legacyProjectRoot,'phase-project.json'), ...
    struct('schemaVersion',1,'id','existing','name','Existing', ...
    'layout','phase-project-v1'));
[~,legacyPaths] = phase_project.open(legacyProjectRoot);
assert(strcmp(legacyPaths.processing,fullfile(legacyProjectRoot,'processing')));
assert(strcmp(legacyPaths.results,fullfile(legacyProjectRoot,'results')));

% Project data never goes into the installation, which updates replace.
assert(phase_project.isInsideInstallation(phase_project.installationRoot()));
assert(phase_project.isInsideInstallation(fullfile(phase_project.installationRoot(),'data','x')));
assert(~phase_project.isInsideInstallation(testRoot));
try
    phase_project.create(fullfile(phase_project.installationRoot(),'not-a-project'),'Bad');
    error('PHASE:SelfTestFailed','A project was created inside the installation.');
catch ME
    assert(strcmp(ME.identifier,'PHASE:ProjectInsideInstallation'),ME.message);
end
assert(~isfolder(fullfile(phase_project.installationRoot(),'not-a-project')));
assert(strcmp(phase_project.chooseProject(legacyProjectRoot,'Test'), ...
    char(java.io.File(legacyProjectRoot).getCanonicalPath())));

% Every module UI can be staged in a writable cache.
installation = phase_project.installationRoot();
uiCache = fullfile(testRoot,'ui-cache');
sources = { ...
    fullfile(installation,'ui','model'), ...
    fullfile(installation,'ui','preprocessing'), ...
    fullfile(installation,'ui','stamps'), ...
    fullfile(installation,'ui','hub')};
modules = {'model','preprocessing','stamps','hub'};
for k = 1:numel(modules)
    uiDir = phase_project.uiRuntime(sources{k},modules{k},uiCache);
    assert(isfile(fullfile(uiDir,'index.html')));
    assert(isfile(fullfile(uiDir,'map.js')));
    assert(isfile(fullfile(uiDir,'assets','PHASE_logo.png')));
    assert(isfolder(fullfile(uiDir,'runtime_logs')));
    assert(isfolder(fullfile(uiDir,'map_tiles')));
end
fprintf('PHASE project self-test passed.\n');
end

function writeFixture(pathValue)
%WRITEFIXTURE Create a small placeholder file.
fid = fopen(pathValue,'w');
assert(fid > 0);
fprintf(fid,'fixture\n');
fclose(fid);
end
