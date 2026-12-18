function value = polygonCoordinates(raw)
%POLYGONCOORDINATES Convert a JSON-decoded coordinate list to an N-by-2 matrix.
if isempty(raw)
    value = zeros(0,2);
elseif iscell(raw)
    try
        if isvector(raw) && all(cellfun(@(row) isnumeric(row) && numel(row)==2,raw))
            rows = cellfun(@(row) reshape(row,1,2),raw,'UniformOutput',false);
            value = vertcat(rows{:});
        else
            value = cell2mat(raw);
        end
    catch
        error('PHASE_Model:invalidPolygon','The AOI polygon coordinates are invalid.');
    end
else
    value = double(raw);
end
value = squeeze(value);
% Flat JSON payloads store alternating longitude and latitude.
if isvector(value) && mod(numel(value),2) == 0
    value = reshape(value,2,[]).';
end
if size(value,2) ~= 2 && size(value,1) == 2, value = value.'; end
if ~isempty(value) && (size(value,2) ~= 2 || any(~isfinite(value(:))))
    error('PHASE_Model:invalidPolygon', ...
        'The AOI polygon must contain finite [longitude, latitude] rows.');
end
end
