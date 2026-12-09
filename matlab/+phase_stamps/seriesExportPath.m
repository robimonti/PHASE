function pathValue = seriesExportPath(exportFolder, exportName)
%SERIESEXPORTPATH Displacement export file of EXPORTNAME (CSV, else XLSX).
%   PATH = phase_stamps.seriesExportPath(EXPORTFOLDER, EXPORTNAME) errors
%   if neither EXPORTNAME.csv nor EXPORTNAME.xlsx exists.
pathValue = fullfile(exportFolder,[exportName '.csv']);
if isfile(pathValue), return; end
pathValue = fullfile(exportFolder,[exportName '.xlsx']);
if isfile(pathValue), return; end
error('PHASE:SeriesExportMissing', ...
    'No displacement export %s.csv or .xlsx in %s. Complete the PSI run and its export first.', ...
    exportName, exportFolder);
end
