function reportProgress(config,percentage,message)
%REPORTPROGRESS Report a progress step of the custom workflow.
%   phase_model_custom.reportProgress(CONFIG, PERCENTAGE, MESSAGE) calls
%   CONFIG.progressCallback(PERCENTAGE, MESSAGE) when the run comes from the
%   PHASE interface, and prints MESSAGE otherwise.
if isfield(config,'progressCallback') && ~isempty(config.progressCallback)
    config.progressCallback(percentage,message);
else
    fprintf('%s\n',message);
end
end
