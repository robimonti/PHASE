function report = inspectStaMPSInstallation(folder, requireWindowsBinaries)
%INSPECTSTAMPSINSTALLATION Check that a StaMPS installation is complete.
%   REPORT = phase_stamps.inspectStaMPSInstallation(FOLDER,
%   REQUIREWINDOWSBINARIES) checks the MATLAB entry points, mt_prep_snap
%   and, on Windows (default) and macOS, the native executables. REPORT has
%   fields ok, folder, errors, warnings, missingMatlab and missingBinaries.

if nargin < 2
    requireWindowsBinaries = ispc;
end
folder = char(string(folder));
report = struct('ok',false,'folder',folder,'errors',{{}}, ...
    'warnings',{{}},'missingMatlab',{{}},'missingBinaries',{{}});

if isempty(strtrim(folder)) || ~isfolder(folder)
    report.errors{end+1} = ['StaMPS installation folder does not exist: ' folder];
    return
end

requiredMatlab = { ...
    fullfile('matlab','stamps.m'), ...
    fullfile('matlab','setparm.m'), ...
    fullfile('matlab','ps_load_initial.m')};
for k = 1:numel(requiredMatlab)
    if ~isfile(fullfile(folder,requiredMatlab{k}))
        report.missingMatlab{end+1} = requiredMatlab{k}; %#ok<AGROW>
    end
end
if isempty(findNamedFile(folder,ternary(ispc,'mt_prep_snap.bat','mt_prep_snap')))
    report.missingMatlab{end+1} = ternary(ispc,'mt_prep_snap.bat','mt_prep_snap');
end
if ~isempty(report.missingMatlab)
    report.errors{end+1} = sprintf( ...
        'The selected folder is not a complete StaMPS runtime. Missing: %s.', ...
        strjoin(report.missingMatlab,', '));
end

if requireWindowsBinaries
    requiredBinaries = { ...
        fullfile('bin','calamp.exe'), ...
        fullfile('bin','cpxsum.exe'), ...
        fullfile('bin','pscphase.exe'), ...
        fullfile('bin','pscdem.exe'), ...
        fullfile('bin','psclonlat.exe'), ...
        fullfile('bin','selpsc_patch.exe'), ...
        fullfile('bin','selsbc_patch.exe'), ...
        fullfile('external','triangle','bin','triangle.exe'), ...
        fullfile('external','snaphu','bin','snaphu.exe')};
    for k = 1:numel(requiredBinaries)
        if ~isfile(fullfile(folder,requiredBinaries{k}))
            report.missingBinaries{end+1} = requiredBinaries{k}; %#ok<AGROW>
        end
    end
    if ~isempty(report.missingBinaries)
        report.errors{end+1} = sprintf( ...
            ['The StaMPS Windows runtime is missing %d mandatory executable(s): %s. ', ...
             'Run the PHASE Windows installer again (install-phase.exe) to restore them.'], ...
            numel(report.missingBinaries),strjoin(report.missingBinaries,', '));
    end
end

if ismac
    requiredMac = { ...
        fullfile('bin','calamp'), fullfile('bin','cpxsum'), ...
        fullfile('bin','pscphase'), fullfile('bin','pscdem'), ...
        fullfile('bin','psclonlat'), fullfile('bin','selpsc_patch'), ...
        fullfile('bin','selsbc_patch'), ...
        fullfile('external','snaphu','bin','snaphu'), ...
        fullfile('external','triangle','bin','triangle'), ...
        fullfile('external','gawk','bin','gawk')};
    for k = 1:numel(requiredMac)
        if ~isfile(fullfile(folder,requiredMac{k}))
            report.missingBinaries{end+1} = requiredMac{k}; %#ok<AGROW>
        end
    end
    if ~isempty(report.missingBinaries)
        report.errors{end+1} = sprintf( ...
            'Apple Silicon StaMPS runtime is missing: %s. Prepare native arm64 tools first.', ...
            strjoin(report.missingBinaries,', '));
    end
end

report.ok = isempty(report.errors);
end

function pathValue = findNamedFile(root,name)
%FINDNAMEDFILE First file called NAME below ROOT, or ''.
pathValue = '';
matches = dir(fullfile(root,'**',name));
matches = matches(~[matches.isdir]);
if ~isempty(matches)
    pathValue = fullfile(matches(1).folder,matches(1).name);
end
end

function out = ternary(condition,yesValue,noValue)
%TERNARY Return YESVALUE if CONDITION is true, otherwise NOVALUE.
if condition, out = yesValue; else, out = noValue; end
end
