function config = uiToConfig(payload)
%UITOCONFIG Convert the values sent by the HTML form to a configuration.
%   CONFIG = phase_model.uiToConfig(PAYLOAD) starts from the default
%   configuration and converts each schema field found in PAYLOAD to its
%   type (boolean, number with empty meaning NaN, date, text). It also
%   copies the hidden custom-model settings and the AOI polygon, and clears
%   covariance values whose method is 'auto'.
%
%   See also phase_model.configToUi, phase_model.schema.

config = phase_model.defaultConfig();
definition = phase_model.schema();
for k = 1:numel(definition.fields)
    meta = definition.fields(k);
    id = meta.id;
    if ~isfield(payload,id), continue; end
    raw = payload.(id);
    switch meta.type
        case 'boolean'
            config.(id) = logical(raw);
        case 'number'
            if isempty(raw)
                config.(id) = NaN;
            else
                value = double(raw);
                if ~isscalar(value) || ~isfinite(value)
                    error('PHASE_Model:invalidNumber', ...
                        '%s must be a finite scalar or empty.',meta.label);
                end
                config.(id) = value;
            end
        case 'date'
            try
                config.(id) = datetime(char(string(raw)), ...
                    'InputFormat','yyyy-MM-dd');
            catch
                error('PHASE_Model:invalidDate', ...
                    '%s must be a valid calendar date.',meta.label);
            end
        otherwise
            config.(id) = char(string(raw));
    end
end

% Advanced settings from existing profiles remain reproducible even though
% their editors are no longer part of the simplified custom panel.
for hidden={'customResidualMean','customParameterCovariance'}
    name=hidden{1};
    if isfield(payload,name),config.(name)=char(string(payload.(name)));end
end

if isfield(payload,'aoi_polygon_lonlat')
    config.aoi_polygon_lonlat = phase_model.polygonCoordinates(payload.aoi_polygon_lonlat);
end

covariancePairs = {
    'dtCov_method_STC1D','dtCov_STC1D'
    'dsCov_method_STC1D','dsCov_STC1D'
    'dtCov_method_STC2D','dtCov_STC2D'
    'dsCov_method_STC2D','dsCov_STC2D'
};
for k = 1:size(covariancePairs,1)
    if strcmp(config.(covariancePairs{k,1}),'auto')
        config.(covariancePairs{k,2}) = NaN;
    end
end
end
