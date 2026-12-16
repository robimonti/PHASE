function ensureEra5Dependencies(progressFcn)
%ENSUREERA5DEPENDENCIES Install the optional ERA5 Python packages on first use.
%   phase_stamps.ensureEra5Dependencies() checks that the Python used by
%   PHASE can import PyAPS 0.3.7, the CDS API, NetCDF4 and SciPy, and
%   installs them with pip when it cannot. The installers and the updater
%   never install these packages: only projects that select ERA5, or users
%   who save/test a CDS API key, need them.
%
%   phase_stamps.ensureEra5Dependencies(PROGRESSFCN) also reports what is
%   happening: PROGRESSFCN(STATE, DETAIL) is called with STATE 'checking'
%   at the start, 'installing' when pip starts downloading or installing
%   (DETAIL is its latest line, e.g. "Collecting netCDF4"), and 'ready'
%   at the end. Calls are at most four per second.
%
%   A successful check is remembered until MATLAB is closed, so it is run
%   once per session. Errors with PHASE:ERA5Dependencies and the pip/probe
%   output when the packages cannot be installed.
%
%   See also phase_stamps.prepareAtmosphere, phase_stamps.cdsSetup.

persistent ready
if nargin < 1 || isempty(progressFcn), progressFcn = @(~,~) []; end
if isequal(ready,true)
    progressFcn('ready','ERA5 Python packages ready');
    return
end

python = phase_preprocessing.resolvePython(getenv('PHASE_PYTHON'));
probe = fullfile(phase_project.installationRoot(),'python','snap2stamps','bin', ...
    'phase_python_dependencies.py');
fprintf('Checking the ERA5 Python packages (first use installs them; this can take a few minutes)...\n');
progressFcn('checking','Checking the ERA5 Python packages');

% java.lang.ProcessBuilder instead of system(): the pip output is read
% line by line while it runs, so the page can follow the installation.
args = javaArray('java.lang.String',5);
args(1) = java.lang.String(python);
args(2) = java.lang.String('-u');
args(3) = java.lang.String(probe);
args(4) = java.lang.String('--ensure');
args(5) = java.lang.String('--era5');
builder = java.lang.ProcessBuilder(args);
builder.redirectErrorStream(true);
environment = builder.environment();
environment.put('PYTHONUNBUFFERED','1');
environment.put('PIP_PROGRESS_BAR','off');
process = builder.start();
process.getOutputStream().close();
stream = process.getInputStream();
reader = java.io.BufferedReader(java.io.InputStreamReader(stream,'UTF-8'));
cleanup = onCleanup(@() reader.close()); %#ok<NASGU>

lines = {};
installing = false;
lastReport = tic;
pending = '';
while true
    if reader.ready()
        line = reader.readLine();
        if isempty(line), continue; end
        text = strtrim(char(line));
        if isempty(text), continue; end
        lines{end+1} = text; %#ok<AGROW>
        fprintf('%s\n',text);
        if ~installing && ~isempty(regexp(text,'^(Collecting|Downloading|Installing|Requirement|Building|Using cached)','once'))
            installing = true;
        end
        if installing, pending = text; end
    elseif ~process.isAlive()
        % Drain what is left after the process ended.
        line = reader.readLine();
        while ~isempty(line)
            text = strtrim(char(line));
            if ~isempty(text), lines{end+1} = text; fprintf('%s\n',text); end %#ok<AGROW>
            line = reader.readLine();
        end
        break
    else
        pause(0.1);
    end
    if installing && ~isempty(pending) && toc(lastReport) > 0.25
        progressFcn('installing',pending);
        pending = '';
        lastReport = tic;
    end
end
status = process.exitValue();
if status ~= 0
    error('PHASE:ERA5Dependencies','ERA5 Python dependencies unavailable: %s', ...
        strjoin(lines(max(1,end-30):end),newline));
end
ready = true;
progressFcn('ready','ERA5 Python packages ready');
end
