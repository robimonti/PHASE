function result = geoSplinterSelfTest()
%GEOSPLINTERSELFTEST Run the geoSplinter analysis binary on a tiny dataset.
%   RESULT = phase_model.geoSplinterSelfTest() writes a six-sample time
%   series, creates its job file, runs geoSplinter_analysis for the current
%   platform and checks that all six output files exist. The data lives in
%   an absolute temporary folder, as in real projects, to catch path
%   problems. RESULT has fields ok, message and executable; failures raise
%   PHASE_Model:geoSplinterSelfTestFailed.

runtimeRoot = phase_model.projectRoot();
functionsDir = fullfile(runtimeRoot,'matlab','science');
addpath(functionsDir);
previousFolder = pwd;
folderRestore = onCleanup(@() cd(previousFolder)); %#ok<NASGU>
cd(runtimeRoot);

% Use an absolute folder outside the engine, as real PHASE 7 projects do.
% A relative folder inside the engine concealed invalid '.\C:\...' paths.
absoluteRoot = [tempname ' PHASE model test'];
cleanup = onCleanup(@() removeTestFolder(absoluteRoot)); %#ok<NASGU>
inputDir = fullfile(absoluteRoot,'data_input');
outputDir = fullfile(absoluteRoot,'data_output');
jobDir = fullfile(absoluteRoot,'job');
mkdir(inputDir);
mkdir(outputDir);
mkdir(jobDir);

% Mirror the short names used by the real temporal workflow. The 2005
% Windows binary has fixed-width filename buffers for some diagnostics.
inputName = 'PS_1.txt';
outputName = 'PS_1_cub';
writematrix([0 0; 1 1; 2 0.2; 3 1.1; 4 0.1; 5 0.9], ...
    fullfile(inputDir,inputName),'Delimiter','space');
jobFile_analysis(1,2,inputName,outputName,6,2,0,5,0,10, ...
    inputDir,outputDir,jobDir);
jobPath = fullfile(jobDir,[outputName '.job']);
jobText = fileread(jobPath);
assert(contains(jobText,fullfile('.','data_input',inputName)) && ...
    ~contains(jobText,absoluteRoot), ...
    'geoSplinter job file must contain short paths relative to its data root.');

switch detectOS()
    case 'windows'
        executable = fullfile(runtimeRoot,'bin','geoSplinter','windows','geoSplinter_analysis');
    case 'linux'
        executable = fullfile(runtimeRoot,'bin','geoSplinter','linux','geoSplinter_analysis');
    case 'macos_intel'
        executable = fullfile(runtimeRoot,'bin','geoSplinter','macos_intel','geoSplinter_analysis');
    case 'macos_apple_silicon'
        executable = fullfile(runtimeRoot,'bin','geoSplinter','macos_apple_silicon','geoSplinter_analysis');
    otherwise
        error('PHASE_Model:unsupportedPlatform', ...
            'Unsupported platform for the geoSplinter self-test.');
end

[status,output] = runGeoSplinter(executable,jobPath);
requiredSuffixes = {'.out.txt','.hdr.txt','.grd.txt', ...
    '.par.txt','.std.txt','.mat.txt'};
requiredPaths = cellfun(@(suffix) ...
    fullfile(outputDir,[outputName suffix]), ...
    requiredSuffixes,'UniformOutput',false);
missing = requiredPaths(~cellfun(@isfile,requiredPaths));
if status ~= 0 || ~isempty(missing)
    error('PHASE_Model:geoSplinterSelfTestFailed', ...
        ['geoSplinter smoke test failed with status %d. Missing outputs: %s. ' ...
         'Process output: %s'], ...
        status,strjoin(missing,', '),strtrim(output));
end

result = struct('ok',true,'message', ...
    'PHASE Model geoSplinter native-runtime self-test passed.', ...
    'executable',char(java.io.File(executable).getPath()));
fprintf('%s\n',result.message);
end

function removeTestFolder(folder)
%REMOVETESTFOLDER Delete the temporary test folder, ignoring errors.
try
    if isfolder(folder), rmdir(folder,'s'); end
catch
end
end
