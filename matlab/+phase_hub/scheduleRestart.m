function result = scheduleRestart(installRoot,projectRoot)
%SCHEDULERESTART Prepare a detached worker before MATLAB is asked to quit.
%   The worker waits for this MATLAB PID; it never terminates a process.
prefix = fileparts(installRoot);
python = phase_preprocessing.resolvePython(getenv('PHASE_PYTHON'));
script = fullfile(installRoot,'python','scripts','restart_phase.py');
parts = {python,script,'prepare','--prefix',prefix,'--pid', ...
    sprintf('%d',feature('getpid')),'--project',projectRoot};
args = javaArray('java.lang.String',numel(parts));
for k=1:numel(parts),args(k)=java.lang.String(parts{k});end
builder=java.lang.ProcessBuilder(args);builder.redirectErrorStream(true);
process=builder.start();process.getOutputStream().close();
reader=java.io.BufferedReader(java.io.InputStreamReader(process.getInputStream(),'UTF-8'));
cleanup=onCleanup(@()reader.close()); %#ok<NASGU>
lines={};line=reader.readLine();
while ~isempty(line),lines{end+1}=char(line);line=reader.readLine();end %#ok<AGROW>
status=process.waitFor();
try
    result=jsondecode(strjoin(lines,newline));
catch
    error('PHASE:RestartUnavailable','The restart worker returned an invalid response. MATLAB has not been closed.');
end
if status~=0 || ~isfield(result,'scheduled') || ~result.scheduled
    if isfield(result,'error'),detail=result.error;else,detail='The restart worker could not start.';end
    error('PHASE:RestartUnavailable','%s',detail);
end
end
