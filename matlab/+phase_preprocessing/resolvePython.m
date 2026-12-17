function [executable, info] = resolvePython(configured, isolated)
%RESOLVEPYTHON Find a Python 3.8+ interpreter for the PHASE scripts.
%   [EXECUTABLE, INFO] = phase_preprocessing.resolvePython(CONFIGURED)
%   tries, in order: CONFIGURED (if it is a real path rather than a generic
%   command), the PHASE_PYTHON environment variable, on Windows the
%   installer choice and the 'py -3' launcher, then python3 and python on
%   the PATH. Each candidate is run to read its version and full path; the
%   first Python 3.8+ wins (pythonw.exe is replaced by python.exe so its
%   output can be captured). INFO has fields source, version, configured,
%   changed and attempts. An error lists the attempts if none is found.
%
%   On Windows the PHASE installer records the selected interpreter in
%   %APPDATA%\PHASE\python.txt. Prefer that file over an ambiguous `python`
%   command, which may still point to Python 2 on machines running StaMPS.

%   Optional ISOLATED=true probes with Python -I. Restart preparation uses
%   this mode so an inherited PYTHONHOME cannot break interpreter discovery.
if nargin < 2, isolated = false; end
if nargin < 1, configured = ''; end
configured = stripOuterQuotes(strtrim(char(string(configured))));
candidates = {};
sources = {};

isGeneric = any(strcmpi(configured, ...
    {'','python','python2','python2.7','python3','python3.11'}));
environmentPython = stripOuterQuotes(strtrim(getenv('PHASE_PYTHON')));
if isGeneric && ~isempty(environmentPython)
    [candidates, sources] = addCandidate(candidates, sources, ...
        environmentPython, 'PHASE_PYTHON environment');
end
if ~isGeneric
    [candidates, sources] = addCandidate(candidates, sources, configured, 'configured value');
end

if ispc
    appData = getenv('APPDATA');
    if ~isempty(appData)
        installerFile = fullfile(appData, 'PHASE', 'python.txt');
        if isfile(installerFile)
            installerPython = stripOuterQuotes(strtrim(fileread(installerFile)));
            [candidates, sources] = addCandidate(candidates, sources, ...
                installerPython, '%APPDATA%\PHASE\python.txt');
        end
    end
    [candidates, sources] = addCandidate(candidates, sources, 'py -3', 'Windows Python launcher');
end

if ~isempty(configured)
    [candidates, sources] = addCandidate(candidates, sources, configured, 'configured value');
end
[candidates, sources] = addCandidate(candidates, sources, 'python3', 'python3 on PATH');
[candidates, sources] = addCandidate(candidates, sources, 'python', 'python on PATH');

attempts = {};
probeCode = [ ...
    'import sys; print(''PHASE_PYTHON=%d.%d|%s'' % ' ...
    '(sys.version_info[0], sys.version_info[1], sys.executable))'];
for k = 1:numel(candidates)
    command = candidateCommand(candidates{k});
    isolationFlag = '';
    if isolated, isolationFlag = ' -I'; end
    [status, output] = system([command isolationFlag ' -c ' quoteArgument(probeCode)]);
    token = regexp(output, ...
        'PHASE_PYTHON=(\d+)\.(\d+)\|([^\r\n]+)', 'tokens', 'once');
    if status == 0 && ~isempty(token)
        major = str2double(token{1});
        minor = str2double(token{2});
        resolved = stripOuterQuotes(strtrim(token{3}));
        if major == 3 && minor >= 8
            % pythonw.exe suppresses/loses stdout in GUI applications. The
            % Preprocessing application captures a sibling python.exe invisibly, so
            % SNAP/Python messages can be streamed into Run monitor.
            if ispc && endsWith(lower(resolved),'pythonw.exe')
                consolePython = fullfile(fileparts(resolved),'python.exe');
                if isfile(consolePython), resolved = consolePython; end
            end
            executable = resolved;
            info = struct( ...
                'source', sources{k}, ...
                'version', sprintf('%d.%d', major, minor), ...
                'configured', configured, ...
                'changed', ~sameExecutable(configured, resolved), ...
                'attempts', {attempts});
            return
        end
        attempts{end+1} = sprintf('%s resolved to unsupported Python %d.%d', ...
            candidates{k}, major, minor); %#ok<AGROW>
    else
        attempts{end+1} = sprintf('%s was unavailable', candidates{k}); %#ok<AGROW>
    end
end

error('PHASE_Preprocessing:python3NotFound', ...
    ['PHASE requires Python 3.8 or newer, but no compatible interpreter was found. ' ...
     'The configured value was "%s". Run the PHASE installer again or set ' ...
     'the Setup > Python field to the full path of python.exe. Tried: %s.'], ...
    configured, strjoin(attempts, '; '));
end

function [candidates, sources] = addCandidate(candidates, sources, value, source)
%ADDCANDIDATE Append VALUE to the candidates unless empty or already listed.
value = stripOuterQuotes(strtrim(char(string(value))));
if isempty(value), return; end
if any(strcmpi(value, candidates)), return; end
candidates{end+1} = value;
sources{end+1} = source;
end

function command = candidateCommand(candidate)
%CANDIDATECOMMAND Command text for a candidate (quoted if it is a path).
standardCommands = {'python','python2','python2.7','python3','python3.11','py -3'};
if any(strcmpi(candidate, standardCommands))
    command = candidate;
else
    command = quoteArgument(candidate);
end
end

function value = quoteArgument(raw)
%QUOTEARGUMENT Quote a command-line argument with double quotes.
value = char(string(raw));
value = strrep(value, '"', '""');
value = ['"' value '"'];
end

function value = stripOuterQuotes(value)
%STRIPOUTERQUOTES Remove one pair of surrounding double quotes.
if numel(value) >= 2 && value(1) == '"' && value(end) == '"'
    value = value(2:end-1);
end
end

function tf = sameExecutable(left, right)
%SAMEEXECUTABLE True if two paths name the same executable.
left = stripOuterQuotes(strtrim(char(string(left))));
right = stripOuterQuotes(strtrim(char(string(right))));
if ispc, tf = strcmpi(left, right); else, tf = strcmp(left, right); end
end
