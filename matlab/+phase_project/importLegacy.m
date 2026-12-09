function [project, report] = importLegacy(legacyRoot, projectRoot, name, mode)
%IMPORTLEGACY Create a project from the results of a PHASE 6 workspace.
%   [PROJECT, REPORT] = phase_project.importLegacy(LEGACYROOT, PROJECTROOT)
%   creates a new project in PROJECTROOT and copies into it the final
%   results found by phase_project.scanLegacy in LEGACYROOT.
%   [...] = phase_project.importLegacy(LEGACYROOT, PROJECTROOT, NAME, MODE)
%   also sets the project name and the import mode:
%     'copy'      - (default) copy the results: a portable snapshot;
%     'reference' - only catalog the original paths, copying nothing.
%
%   Outputs:
%     project - Manifest of the new project.
%     report  - Import catalog, also saved as legacy-import.json in the
%               project's log folder.
%
%   Raw SAR data and partial processing state are never migrated. The new
%   project must lie outside the legacy workspace. A file that cannot be
%   copied is marked 'copy-failed' in the report and raises a warning.
%
%   See also phase_project.scanLegacy, phase_project.importedResults.

if nargin < 3, name = ''; end
if nargin < 4 || isempty(mode), mode = 'copy'; end
mode = char(string(mode));
if ~any(strcmp(mode,{'copy','reference'}))
    error('PHASE:ImportModeInvalid','Mode must be copy or reference.');
end
target = phase_project.paths(projectRoot);
inventory = phase_project.scanLegacy(legacyRoot,target);
if isempty(inventory.items)
    error('PHASE:NoLegacyResults', ...
        'No Model output or StaMPS EXPORT products found in %s.',inventory.sourceRoot);
end
% Refuse a destination inside the source: the copy would recurse.
source = inventory.sourceRoot;
targetForComparison = target.root;
sourceForComparison = source;
if ispc
    targetForComparison = lower(targetForComparison);
    sourceForComparison = lower(sourceForComparison);
end
if strcmp(targetForComparison,sourceForComparison) || ...
        startsWith(targetForComparison,[sourceForComparison filesep])
    error('PHASE:ImportTargetInsideSource', ...
        'Choose a new project folder outside the legacy workspace.');
end
if isempty(name)
    [~,name] = fileparts(source);
end
[project,p] = phase_project.create(target.root,name);
items = inventory.items;
for k = 1:numel(items)
    items(k).status = mode;
    if strcmp(mode,'copy')
        destination = fullfile(p.root,items(k).relativeDestination);
        destinationFolder = fileparts(destination);
        if ~isfolder(destinationFolder), mkdir(destinationFolder); end
        [ok,message] = copyfile(items(k).source,destination);
        if ~ok
            items(k).status = 'copy-failed';
            warning('PHASE:LegacyCopyFailed','%s: %s',items(k).source,message);
        end
    end
end
report = struct( ...
    'schemaVersion',1, ...
    'sourceRoot',source, ...
    'mode',mode, ...
    'importedAt',char(datetime('now','TimeZone','UTC', ...
        'Format','yyyy-MM-dd''T''HH:mm:ss''Z''')), ...
    'modelRuns',inventory.modelRuns, ...
    'stampsDatasets',inventory.stampsDatasets, ...
    'totalBytes',inventory.totalBytes, ...
    'items',items);
phase_project.writeJson(fullfile(p.imports,'legacy-import.json'),report);
end
