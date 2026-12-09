function metadata = seriesMetadata(exportFolder, exportName)
%SERIESMETADATA Metadata of a PSI displacement export, or an empty struct.
%   METADATA = phase_stamps.seriesMetadata(EXPORTFOLDER, EXPORTNAME)
%   decodes EXPORTFOLDER/EXPORTNAME_series.json. A missing or unreadable
%   file (exports of older versions) gives struct().
%
%   Fields written by PHASE StaMPS: quantity, units, valueType, the
%   atmospheric-correction flags, timeOrigin (date of day 0, yyyy-MM-dd)
%   and wavelengthM (radar wavelength, m); derived exports add reference
%   or unwrapCorrection.
metadata = struct();
pathValue = fullfile(exportFolder,[exportName '_series.json']);
if ~isfile(pathValue), return; end
try
    metadata = jsondecode(fileread(pathValue));
catch
    metadata = struct();
end
end
