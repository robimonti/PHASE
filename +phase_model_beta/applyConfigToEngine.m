function applyConfigToEngine(engine,config)
%APPLYCONFIGTOENGINE Apply a Model configuration to the processing engine.
%   phase_model_beta.applyConfigToEngine(ENGINE, CONFIG) checks that ENGINE
%   is a valid phase_model_beta.ProcessingEngine and CONFIG a scalar
%   structure, then calls ENGINE.applyConfig(CONFIG).
%
%   See also phase_model_beta.ProcessingEngine.

if isempty(engine) || ~isvalid(engine)
    error('PHASE_Model_beta:engineUnavailable', ...
        'The PHASE Model processing engine is not available.');
end
if ~isstruct(config) || ~isscalar(config)
    error('PHASE_Model_beta:invalidEngineConfig', ...
        'The PHASE Model configuration must be a scalar structure.');
end

engine.applyConfig(config);
end
