function names = listSeriesExports(workDir, baseName)
%LISTSERIESEXPORTS Displacement exports of a dataset: the run and its derivatives.
%   NAMES = phase_stamps.listSeriesExports(WORKDIR, BASENAME) returns a
%   cell array with BASENAME first (if its CSV or XLSX exists), followed by
%   the exports derived from it (<BASENAME>_..., such as _ref01 or _unw01)
%   that have a _series.json, sorted by name.
%
%   See also phase_stamps.writeDerivedExport.
exportFolder = fullfile(workDir,'EXPORT');
names = {};
if isfile(fullfile(exportFolder,[baseName '.csv'])) || isfile(fullfile(exportFolder,[baseName '.xlsx']))
    names = {baseName};
end
listing = dir(fullfile(exportFolder,[baseName '_*_series.json']));
derived = sort(erase({listing.name},'_series.json'));
for k = 1:numel(derived)
    if isfile(fullfile(exportFolder,[derived{k} '.csv'])) || isfile(fullfile(exportFolder,[derived{k} '.xlsx']))
        names{end+1} = derived{k}; %#ok<AGROW>
    end
end
end
