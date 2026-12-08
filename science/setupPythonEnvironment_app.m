function setupPythonEnvironment_app(pythonPath_input)
%SETUPPYTHONENVIRONMENT_APP Non-interactive Python setup used by the PHASE apps.
%   Keeps the loaded pyenv, or loads PYTHONPATH_INPUT out of process. On
%   Windows the resolved interpreter is written to %APPDATA%\PHASE\python.txt
%   so StaMPS uses the same Python.

% Check the current Python environment
pyInfo = pyenv();

% If the environment is already loaded and functional
if pyInfo.Status == "Loaded"
    disp('Using the current Python environment:');
    disp(pyInfo.Executable);
else
    % Prompt the user to provide the Python path
    fprintf('Configuring the selected Python interpreter.\n');
    pythonPath = pythonPath_input;
    
    % Set the provided Python environment
    try
        pyenv('Version', pythonPath, 'ExecutionMode', 'OutOfProcess');
        fprintf('Successfully configured Python environment: %s\n', pythonPath);
    catch ME
        error('Failed to configure Python environment: %s\n', ME.message);
    end
end

% Report dependencies are checked externally by the Model engine before
% processing, using the exact interpreter used by report formatters.

% Share resolved Python executable with StaMPS on Windows via
% %APPDATA%\PHASE\python.txt so the .bat shim can honor the same
% interpreter MATLAB/PHASE is using.
pythonPath = char(pyenv().Executable);
if ispc
    appdata = getenv('APPDATA');
    if ~isempty(appdata)
        phase_dir = fullfile(appdata, 'PHASE');
        if ~exist(phase_dir, 'dir'); mkdir(phase_dir); end
        fid = fopen(fullfile(phase_dir, 'python.txt'), 'w', 'native', 'UTF-8');
        if fid ~= -1
            fprintf(fid, '%s', pythonPath);
            fclose(fid);
        end
    end
end
end