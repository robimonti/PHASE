function result = cdsSetup(action,token,progressFcn)
%CDSSETUP Check, save or test the Copernicus CDS API key used for ERA5.
%   RESULT = phase_stamps.cdsSetup(ACTION) with ACTION 'status' or 'test'
%   and RESULT = phase_stamps.cdsSetup('save',KEY) run
%   python/atmosphere/cds_setup.py and return its answer: a struct with ok
%   (logical), message and, when known, configured, source ('profile',
%   'cdsapirc' or 'none') and stage.
%
%   'status' only says whether a configuration exists (PHASE profile,
%   CDSAPI_KEY or ~/.cdsapirc). 'test' and 'save' check the API key with
%   the CDS server; 'save' stores it in ~/.phase/cds.json (Windows DPAPI,
%   or a file readable only by the user) only after the check succeeds.
%
%   RESULT = phase_stamps.cdsSetup(..., PROGRESSFCN) reports the stages:
%   PROGRESSFCN(STAGE, STATE, DETAIL) with STAGE 'packages' or 'verify'
%   and STATE 'running', 'installing' or 'done'.
%
%   The API key travels on the process stdin: never on the command line,
%   in project files or in logs. 'save' and 'test' first make sure the
%   optional ERA5 packages are installed (phase_stamps.ensureEra5Dependencies).
%
%   See also phase_stamps.ensureEra5Dependencies, phase_stamps.prepareAtmosphere.

if nargin < 2, token = ''; end
if nargin < 3 || isempty(progressFcn), progressFcn = @(~,~,~) []; end
if ~any(strcmp(action,{'status','save','test'}))
    error('PHASE:CDSAction','Invalid CDS setup action.');
end
if ~strcmp(action,'status')
    phase_stamps.ensureEra5Dependencies(@(state,detail) progressFcn('packages', ...
        packageState(state),detail));
    progressFcn('verify','running','Checking the API key with CDS');
end

python = phase_preprocessing.resolvePython(getenv('PHASE_PYTHON'));
script = fullfile(phase_project.installationRoot(),'python','atmosphere','cds_setup.py');

% java.lang.ProcessBuilder (not system) so the key can be written to
% stdin without ever appearing in a command line.
args = javaArray('java.lang.String',3);
args(1) = java.lang.String(python);
args(2) = java.lang.String(script);
args(3) = java.lang.String(action);
builder = java.lang.ProcessBuilder(args);
builder.redirectErrorStream(true);
process = builder.start();
writer = java.io.OutputStreamWriter(process.getOutputStream(),'UTF-8');
if strcmp(action,'save')
    writer.write(jsonencode(struct('token',char(string(token)))));
end
writer.close();
clear token

% cds_setup.py limits each request to 15 s; 50 s leaves room for the
% Python start-up and the import of the CDS client.
if ~process.waitFor(50,java.util.concurrent.TimeUnit.SECONDS)
    process.destroyForcibly();
    result = struct('ok',false,'stage','verify', ...
        'message','CDS did not answer within 50 seconds. Check your internet connection and retry.');
    return
end

% The script prints a single JSON line (third-party output is suppressed).
reader = java.io.BufferedReader(java.io.InputStreamReader(process.getInputStream(),'UTF-8'));
cleanup = onCleanup(@()reader.close()); %#ok<NASGU>
output = '';
line = reader.readLine();
while ~isempty(line)
    output = [output char(line)]; %#ok<AGROW>
    line = reader.readLine();
end
try
    result = jsondecode(output);
catch
    result = struct('ok',false,'stage','verify', ...
        'message','The API key check could not run. Check the ERA5 Python packages.');
end
end

function value = packageState(state)
%PACKAGESTATE Stage state for an ensureEra5Dependencies state.
switch state
    case 'ready', value = 'done';
    case 'installing', value = 'installing';
    otherwise, value = 'running';
end
end
