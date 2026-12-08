function [status,output]=runReportCommand(app,command)
%RUNREPORTCOMMAND Run an Excel formatting command and record failures.
%   [STATUS, OUTPUT] = phase_model_beta.runReportCommand(APP, COMMAND) runs
%   COMMAND hidden. A failure does not stop the run, so the remaining data
%   still reaches the workbook, but it is added to
%   APP.ReportFormattingErrors and the run fails at the end.
%
%   See also phase_model_beta.assertReportComplete.
[status,output]=phase_model_beta.runCommandHidden(app,command,'Excel report formatting');
if status~=0
    app.ReportFormattingErrors{end+1}=sprintf('exit %d: %s',status,strtrim(output));
end
end
