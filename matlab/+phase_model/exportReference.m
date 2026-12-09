function [centerLonLat, radiusM] = exportReference(exportPath)
%EXPORTREFERENCE Reference area of a PSI displacement export.
%   [CENTERLONLAT, RADIUSM] = phase_model.exportReference(EXPORTPATH)
%   returns the circular reference area the displacements of EXPORTPATH
%   are referred to:
%     - for an export re-referenced by PHASE StaMPS, the area recorded in
%       <export>_series.json next to it;
%     - otherwise the StaMPS reference (ref_centre_lonlat, ref_radius) in
%       input_StaMPS.mat of the dataset folder (parent of EXPORT).
%   Returns [NaN NaN] and NaN when unknown, when StaMPS used the whole
%   area as reference (centre 0, 0) or for a polygonal area.
%
%   See also phase_stamps.createReferencedExport.

centerLonLat = [NaN NaN];
radiusM = NaN;
[folder, name] = fileparts(exportPath);

metadataPath = fullfile(folder, [name '_series.json']);
if isfile(metadataPath)
    try
        metadata = jsondecode(fileread(metadataPath));
        if isfield(metadata,'reference') && isfield(metadata.reference,'area')
            area = metadata.reference.area;
            if isfield(area,'type') && strcmpi(area.type,'circle')
                centerLonLat = double(area.centerLonLat(:))';
                radiusM = double(area.radiusM);
            end
            return
        end
    catch
        % An unreadable metadata file falls back to the StaMPS settings.
    end
end

configPath = fullfile(fileparts(folder), 'input_StaMPS.mat');
if ~isfile(configPath), return; end
try
    saved = load(configPath, 'ref_centre_lonlat', 'ref_radius');
catch
    return
end
if ~isfield(saved,'ref_centre_lonlat') || ~isfield(saved,'ref_radius'), return; end
centre = double(saved.ref_centre_lonlat(:))';
if numel(centre) == 2 && ~(centre(1) == 0 && centre(2) == 0)
    centerLonLat = centre;
    radiusM = double(saved.ref_radius);
end
end
