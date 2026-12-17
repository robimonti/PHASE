function options = defaultOptions(options)
%DEFAULTOPTIONS Options of the geometry combination, with defaults filled in.
%   OPTIONS = phase_combine.defaultOptions(OPTIONS) adds the missing fields:
%     stepDays (12)             - spacing of the common epochs (days)
%     components ('auto')       - 'auto', '2D' (east, up) or '3D'
%     maxNorthAmplification (6) - 'auto' uses 3D only if the noise of north
%                                 is amplified at most this much
%     nodeTolerance (0.05)      - metres for two model nodes to coincide
%     minOverlapDays (60)       - shortest acceptable common period
%     allowDifferentReference   - true to combine models whose reference
%       (false)                   areas differ (a warning instead of an error)
if nargin < 1 || isempty(options), options = struct(); end
defaults = struct('stepDays',12,'components','auto','maxNorthAmplification',6, ...
    'nodeTolerance',0.05,'minOverlapDays',60,'allowDifferentReference',false);
for name = fieldnames(defaults)'
    if ~isfield(options,name{1}) || isempty(options.(name{1}))
        options.(name{1}) = defaults.(name{1});
    end
end
options.components = char(string(options.components));
options.allowDifferentReference = logical(options.allowDifferentReference);
if ~any(strcmp(options.components,{'auto','2D','3D'}))
    error('PHASE_Combine:options','components must be ''auto'', ''2D'' or ''3D''.');
end
if ~(isnumeric(options.stepDays) && isscalar(options.stepDays) && isfinite(options.stepDays) && options.stepDays > 0)
    error('PHASE_Combine:options','stepDays must be a positive number of days.');
end
end
