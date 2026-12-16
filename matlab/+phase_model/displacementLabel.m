function label = displacementLabel(action, quantity)
%DISPLACEMENTLABEL Words used in figures and reports for the modelled series.
%   LABEL = phase_model.displacementLabel() returns the labels of the
%   series being modelled, a struct with fields:
%     name     - e.g. 'LOS displacement', 'Vertical displacement'
%     sentence - how the report describes it, e.g. 'along the satellite
%                Line Of Sight (LOS)', 'as vertical motion, positive up'
%     unit     - e.g. 'LOS millimetres', 'millimetres'
%     isLos    - true for a line-of-sight series
%
%   phase_model.displacementLabel('set', QUANTITY) uses the quantity of
%   the export metadata (_series.json), for example the east-west or
%   vertical series of "Combine geometries"; an empty or unknown
%   QUANTITY means line of sight. phase_model.displacementLabel('reset')
%   goes back to line of sight.
%
%   See also phase_stamps.seriesMetadata, phase_combine.write.
persistent current
if isempty(current), current = labelsFor(''); end
if nargin >= 1
    switch lower(char(string(action)))
        case 'set'
            if nargin < 2, quantity = ''; end
            current = labelsFor(quantity);
        case 'reset'
            current = labelsFor('');
        otherwise
            error('PHASE:InvalidLabelAction','Unknown action "%s".',char(string(action)));
    end
end
label = current;
end

function label = labelsFor(quantity)
quantity = lower(char(string(quantity)));
label = struct('name','LOS displacement', ...
    'sentence','along the satellite Line Of Sight (LOS)', ...
    'unit','LOS millimetres','isLos',true);
if contains(quantity,'vertical')
    label = struct('name','Vertical displacement', ...
        'sentence','as vertical motion, positive up','unit','millimetres','isLos',false);
elseif contains(quantity,'east')
    label = struct('name','East-west displacement', ...
        'sentence','as east-west motion, positive east','unit','millimetres','isLos',false);
elseif contains(quantity,'north')
    label = struct('name','North-south displacement', ...
        'sentence','as north-south motion, positive north','unit','millimetres','isLos',false);
end
end
