function results = importedResults(projectRoot)
%IMPORTEDRESULTS List the legacy results recorded in a project.
%   RESULTS = phase_project.importedResults(PROJECTROOT) reads the catalog
%   written by phase_project.importLegacy and returns one struct per item:
%     kind   - Result type, e.g. 'model-report' or 'stamps-export'.
%     path   - Copy inside the project, or the original file if referenced.
%     exists - True if PATH is still present on disk.
%     copied - True if the item was copied into the project.
%     source - Original path in the legacy workspace.
%
%   Returns an empty struct array when the project has no catalog.

[~,p] = phase_project.open(projectRoot);
catalogPath = fullfile(p.imports,'legacy-import.json');
results = struct('kind',{},'path',{},'exists',{},'copied',{},'source',{});
if ~isfile(catalogPath), return; end
catalog = jsondecode(fileread(catalogPath));
if ~isfield(catalog,'schemaVersion') || catalog.schemaVersion ~= 1 || ...
        ~isfield(catalog,'items')
    error('PHASE:ImportCatalogInvalid','Invalid import catalog: %s.',catalogPath);
end
for k = 1:numel(catalog.items)
    item = catalog.items(k);
    copied = strcmp(char(string(item.status)),'copy');
    if copied
        pathValue = fullfile(p.root,char(string(item.relativeDestination)));
    else
        pathValue = char(string(item.source));
    end
    results(end+1) = struct( ...
        'kind',char(string(item.kind)), ...
        'path',pathValue, ...
        'exists',isfile(pathValue), ...
        'copied',copied, ...
        'source',char(string(item.source))); %#ok<AGROW>
end
end
