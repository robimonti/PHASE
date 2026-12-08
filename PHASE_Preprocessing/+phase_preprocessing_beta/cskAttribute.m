function value = cskAttribute(path, name, locations, kind)
%CSKATTRIBUTE Read one COSMO-SkyMed HDF5 attribute, or an empty default.
%   VALUE = phase_preprocessing_beta.cskAttribute(PATH, NAME, LOCATIONS, KIND)
%   reads the attribute NAME of the HDF5 file PATH. Missing attributes give
%   '' (text), NaN (number) or [] (vector, xyz).
%
% Tries each group in LOCATIONS in order. KIND is 'text', 'number'
% (first element), 'vector' (column) or 'xyz' (N-by-3 matrix). Names follow
% the CSK product specification as read by ISCE2 and SNAP: e.g.
% 'State Vectors Times' and 'ECEF Satellite Position' at the root,
% 'Polarisation' and 'Range Focusing Bandwidth' in /S01, and the incidence
% and zero-Doppler times in /S01/SBI.
switch kind
    case 'text', value = '';
    case 'number', value = NaN;
    otherwise, value = [];
end
raw = [];
found = false;
for k = 1:numel(locations)
    try
        raw = h5readatt(path, locations{k}, name);
        found = true;
        break
    catch
    end
end
if ~found || isempty(raw), return; end
switch kind
    case 'text'
        if iscell(raw), raw = raw{1}; end
        if isstring(raw), raw = raw(1); end
        if ischar(raw) || isstring(raw)
            value = char(raw);
            value = strtrim(value(value ~= 0));
        end
    case 'number'
        if isnumeric(raw), value = double(raw(1)); end
    case 'vector'
        if isnumeric(raw), value = double(raw(:)); end
    case 'xyz'
        if ~isnumeric(raw), return; end
        raw = double(raw);
        % Row-major N-by-3 arrays written by C or Python appear transposed
        % in MATLAB, so accept both orientations.
        if size(raw, 2) == 3
            value = raw;
        elseif size(raw, 1) == 3
            value = raw.';
        elseif mod(numel(raw), 3) == 0
            value = reshape(raw, 3, []).';
        end
end
end
