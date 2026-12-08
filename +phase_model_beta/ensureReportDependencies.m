function ensureReportDependencies(app, executable)
%ENSUREREPORTDEPENDENCIES Check the Python packages of the Excel report.
%   phase_model_beta.ensureReportDependencies(APP, EXECUTABLE) runs
%   pythonScripts/reportDependencies.py --ensure with the Python interpreter
%   EXECUTABLE. It raises PHASE_Model_beta:reportDependencies if the packages
%   cannot be prepared, so the run fails before any modelling starts rather
%   than after hours of processing.
script=fullfile(phase_model_beta.projectRoot(),'pythonScripts','reportDependencies.py');
command=sprintf('"%s" "%s" --ensure',executable,script);
[status,output]=phase_model_beta.runCommandHidden(app,command,'Excel report dependency check');
if status~=0
    error('PHASE_Model_beta:reportDependencies', ...
        'Excel report dependencies could not be prepared in %s. No modelling has started. Details: %s',executable,output);
end
end
