function executable = resolvePythonPath(configured)
%RESOLVEPYTHONPATH Python interpreter used for the Excel report.
%   EXECUTABLE = phase_model_beta.resolvePythonPath(CONFIGURED) returns, in
%   order of preference:
%     1. CONFIGURED, if not empty: a saved input_model.mat remains authoritative;
%     2. the PHASE_PYTHON environment variable;
%     3. on Windows, the path in %APPDATA%\PHASE\python.txt, written by the
%        installer and shared with the Preprocessing and StaMPS modules;
%     4. 'python' on Windows, 'python3' elsewhere.
%   Surrounding double quotes are removed.

if nargin < 1
    configured = '';
end
executable = stripOuterQuotes(strtrim(char(string(configured))));
if ~isempty(executable)
    return
end

executable = stripOuterQuotes(strtrim(getenv('PHASE_PYTHON')));
if ~isempty(executable)
    return
end

if ispc
    appData = getenv('APPDATA');
    if ~isempty(appData)
        installerFile = fullfile(appData, 'PHASE', 'python.txt');
        if isfile(installerFile)
            executable = stripOuterQuotes(strtrim(fileread(installerFile)));
            if ~isempty(executable)
                return
            end
        end
    end
end

% Keep the same portable fallback used by the original Model app. The
% concrete interpreter can still be selected from the visible setup field.
executable = 'python3';
if ispc
    executable = 'python';
end
end

function value = stripOuterQuotes(value)
%STRIPOUTERQUOTES Remove one pair of surrounding double quotes.
if numel(value) >= 2 && value(1) == '"' && value(end) == '"'
    value = value(2:end-1);
end
end
