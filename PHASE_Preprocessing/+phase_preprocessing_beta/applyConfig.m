function applyConfig(engine, cfg)
%APPLYCONFIG Copy the run options of a configuration to the engine.
%   phase_preprocessing_beta.applyConfig(ENGINE, CFG) sets the
%   constellation, the update mode and the optional outputs (coherence,
%   LIA) of ENGINE and clears its stop flag. The other settings are read by
%   ENGINE.run from the saved input_preprocessing.mat.
%
%   See also phase_preprocessing_beta.ProcessingEngine.
engine.constellation = string(cfg.constellation);
engine.StopFlag = false;
engine.GenerateCoherence = logical(cfg.generate_coherence);
engine.GenerateLia = logical(cfg.generate_lia);
engine.update_processed_data_SEN = double(cfg.update_processed_data);
end
