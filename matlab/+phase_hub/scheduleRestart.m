function result = scheduleRestart(installRoot,projectRoot)
%SCHEDULERESTART Prepare a detached worker before MATLAB is asked to quit.
%   The worker waits for this MATLAB PID; it never terminates a process.
%   Python runs isolated (-I) and without the PYTHON* variables an
%   in-process MATLAB Python may have set, so its start-up cannot fail or
%   print text before the JSON reply. Only the last JSON line is decoded;
%   any other output is quoted in the error for diagnosis.
prefix = fileparts(installRoot);
python = phase_preprocessing.resolvePython(getenv('PHASE_PYTHON'),true);
script = fullfile(installRoot,'python','scripts','restart_phase.py');
if ~isfile(script)
    error('PHASE:RestartUnavailable','The restart worker is missing from this installation.');
end
parts = {python,'-I',script,'prepare','--prefix',prefix,'--pid', ...
    sprintf('%d',feature('getpid'))};
% Without an open project the option is left out: on Windows Java drops
% empty arguments, which would leave --project without its value.
projectRoot = strtrim(char(string(projectRoot)));
if ~isempty(projectRoot)
    parts = [parts,{'--project',projectRoot}];
end
args = javaArray('java.lang.String',numel(parts));
for k=1:numel(parts),args(k)=java.lang.String(parts{k});end
builder=java.lang.ProcessBuilder(args);builder.redirectErrorStream(true);
environment=builder.environment();
for name={'PYTHONHOME','PYTHONPATH','PYTHONSTARTUP','PYTHONUSERBASE','PYTHONEXECUTABLE'}
    environment.remove(name{1});
end
environment.put('PYTHONIOENCODING','utf-8');
process=builder.start();process.getOutputStream().close();
reader=java.io.BufferedReader(java.io.InputStreamReader(process.getInputStream(),'UTF-8'));
cleanup=onCleanup(@()reader.close());
% Read to the end: blank lines must not stop the loop (a null ends it).
lines={};line=reader.readLine();
while ischar(line) || isa(line,'java.lang.String')
    lines{end+1}=strtrim(char(line)); %#ok<AGROW>
    line=reader.readLine();
end
status=process.waitFor();
result=struct();
for k=numel(lines):-1:1
    if startsWith(lines{k},'{')
        try
            result=jsondecode(lines{k});
            break
        catch
        end
    end
end
if isempty(fieldnames(result))
    output=strtrim(strjoin(lines,newline));
    if strlength(output)>600,output=[extractBefore(output,600) '…'];end
    if isempty(output),output='(no output)';end
    error('PHASE:RestartUnavailable', ...
        'The restart worker returned an invalid response (exit code %d): %s',status,output);
end
if status~=0 || ~isfield(result,'scheduled') || ~result.scheduled
    if isfield(result,'error'),detail=char(string(result.error));else,detail='The restart worker could not start.';end
    error('PHASE:RestartUnavailable','%s',detail);
end
end
