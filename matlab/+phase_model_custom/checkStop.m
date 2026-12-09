function stop=checkStop(options)
%CHECKSTOP Give the user interface a chance to cancel the computation.
%   STOP = phase_model_custom.checkStop(OPTIONS) calls OPTIONS.stopCheck()
%   when it is set; that callback throws an error to abort the run. STOP is
%   always false so the function can also serve as an optimiser OutputFcn.
stop=false;
if isfield(options,'stopCheck') && ~isempty(options.stopCheck)
    options.stopCheck();
end
end
