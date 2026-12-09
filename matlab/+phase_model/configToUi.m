function value = configToUi(config)
%CONFIGTOUI Convert a Model configuration into JSON-friendly values.
%   VALUE = phase_model.configToUi(CONFIG) returns CONFIG with the
%   first displacement date (t0IN) as 'yyyy-MM-dd' text and every scalar NaN
%   replaced by [], so that the HTML page receives empty fields.
%
%   See also phase_model.uiToConfig.

value = config;
value.t0IN = char(datetime(config.t0IN,'Format','yyyy-MM-dd'));
names = fieldnames(value);
for k = 1:numel(names)
    item = value.(names{k});
    if isnumeric(item) && isscalar(item) && isnan(item)
        value.(names{k}) = [];
    end
end
end
