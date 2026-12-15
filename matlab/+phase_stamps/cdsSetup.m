function result=cdsSetup(action,token)
%CDSSETUP Exchange credentials over stdin, never argv, project files or logs.
if nargin<2,token='';end
if ~any(strcmp(action,{'status','save','test'}))
    error('PHASE:CDSAction','Invalid CDS setup action.');
end
python=phase_preprocessing.resolvePython(getenv('PHASE_PYTHON'));
script=fullfile(phase_project.installationRoot(),'python','atmosphere','cds_setup.py');
args=javaArray('java.lang.String',3);
args(1)=java.lang.String(python);args(2)=java.lang.String(script);args(3)=java.lang.String(action);
builder=java.lang.ProcessBuilder(args);builder.redirectErrorStream(true);
process=builder.start();
writer=java.io.OutputStreamWriter(process.getOutputStream(),'UTF-8');
if strcmp(action,'save'),writer.write(jsonencode(struct('token',char(string(token)))));end
writer.close();token=''; %#ok<NASGU>
if ~process.waitFor(50,java.util.concurrent.TimeUnit.SECONDS)
    process.destroyForcibly();
    result=struct('ok',false,'message','CDS connection timed out. Check internet access and retry.');return;
end
reader=java.io.BufferedReader(java.io.InputStreamReader(process.getInputStream(),'UTF-8'));
cleanup=onCleanup(@()reader.close()); %#ok<NASGU>
output='';line=reader.readLine();
while ~isempty(line)
    output=[output char(line)]; %#ok<AGROW>
    line=reader.readLine();
end
try,result=jsondecode(output);
catch,result=struct('ok',false,'message','CDS setup could not be completed. Check Python dependencies.');end
end
