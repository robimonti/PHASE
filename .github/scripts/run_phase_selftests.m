function results = run_phase_selftests()
%RUN_PHASE_SELFTESTS Run the MATLAB self-tests of the PHASE packages.
%   run_phase_selftests() adds the PHASE checkout that holds this script to
%   the MATLAB path, runs every package self-test, prints one line per test
%   and raises an error if any failed (used by the GitHub workflow).
%   RESULTS = run_phase_selftests() returns a struct array (name, passed,
%   seconds, message) and does not raise an error for failures.

phaseRoot = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(phaseRoot, fullfile(phaseRoot,'matlab'), fullfile(phaseRoot,'matlab','tools'));
tests = {
    'phase_project.selfTest'
    'phase_project.workflowStatusSelfTest'
    'phase_project.geometrySelfTest'
    'phase_project.trackSelfTest'
    'phase_preprocessing.selfTest'
    'phase_preprocessing.projectPathsSelfTest'
    'phase_preprocessing.cskBaselinesSelfTest'
    'phase_preprocessing.cskStackSelfTest'
    'phase_preprocessing.cskResumeSelfTest'
    'phase_stamps.selfTest'
    'phase_stamps.projectSelfTest'
    'phase_stamps.psiAreaSelfTest'
    'phase_stamps.seriesExportSelfTest'
    'phase_stamps.rereferenceSelfTest'
    'phase_stamps.unwrapJumpsSelfTest'
    'phase_stamps.atmosphereSelfTest'
    'phase_model.selfTest'
    'phase_model.geoSplinterSelfTest'
    'phase_model.scientificSelfTest'
    'phase_model.queryPointsSelfTest'
    'phase_model_science.selfTest'
    'phase_model_science.nativeIntegrationSelfTest'
    'phase_model_science.residualFieldSelfTest'
    'phase_model_custom.scientificSelfTest'
    'phase_model_custom.filterIntegrationSelfTest'
    'phase_uncertainty.selfTest'
    'phase_combine.selfTest'
};
results = struct('name',{},'passed',{},'seconds',{},'message',{});
startFolder = pwd;
for k = 1:numel(tests)
    entry = struct('name',tests{k},'passed',true,'seconds',0,'message','');
    timer = tic;
    try
        evalc(tests{k});
    catch ME
        entry.passed = false;
        entry.message = ME.message;
    end
    cd(startFolder);
    entry.seconds = toc(timer);
    if entry.passed
        fprintf('PASS  %-48s %6.1f s\n',entry.name,entry.seconds);
    else
        fprintf('FAIL  %-48s %s\n',entry.name,entry.message);
    end
    results(end+1) = entry; %#ok<AGROW>
end
failed = ~[results.passed];
fprintf('\n%d passed, %d failed (PHASE at %s)\n',nnz(~failed),nnz(failed),phaseRoot);
if nargout == 0
    if any(failed)
        error('PHASE:SelfTestsFailed','%d MATLAB self-test(s) failed.',nnz(failed));
    end
    clear results
end
end
