function throwIfStopped(engine)
%THROWIFSTOPPED Let the UI react and stop the run if the user asked to.
%   phase_model_beta.throwIfStopped(ENGINE) processes pending UI events and
%   raises PHASE_Model_beta:hardStopped when ENGINE.StopRequested is true.
%   Called at safe checkpoints of the run; partial outputs are kept.

drawnow limitrate
if ~isempty(engine) && isvalid(engine) && engine.StopRequested
    error('PHASE_Model_beta:hardStopped', ...
        'Processing was stopped by the user. Partial output remains available for diagnostics.');
end
end
