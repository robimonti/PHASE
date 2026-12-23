function moved = restoreHiddenStack(folder)
%RESTOREHIDDENSTACK Put back the products set aside by an interrupted update.
%   MOVED = phase_preprocessing.restoreHiddenStack(FOLDER) moves the
%   content of FOLDER/_update_hidden/<time>/ back to FOLDER and returns the
%   number of items moved. During an update PHASE sets the finished dates
%   aside; if MATLAB closes meanwhile they stay there. Existing files are
%   never overwritten: such items are left in _update_hidden.
%
%   See also phase_preprocessing.ProcessingEngine.
moved = 0;
root = fullfile(folder,'_update_hidden');
runs = children(root);
for r = 1:numel(runs)
    groups = children(fullfile(root,runs{r}));
    for g = 1:numel(groups)
        moved = moved + putBack(fullfile(root,runs{r},groups{g}),fullfile(folder,groups{g}));
    end
end
if isfolder(root)
    left = dir(fullfile(root,'**','*'));
    if all([left.isdir]), rmdir(root,'s'); end
end
end

function moved = putBack(source,target)
%PUTBACK Move SOURCE to TARGET; merge folders present in both places.
moved = 0;
if ~isfolder(target) && ~isfile(target)
    if ~isfolder(fileparts(target)), mkdir(fileparts(target)); end
    movefile(source,target); moved = 1;
elseif isfolder(source) && isfolder(target)
    names = children(source);
    for k = 1:numel(names)
        moved = moved + putBack(fullfile(source,names{k}),fullfile(target,names{k}));
    end
end
end

function names = children(folder)
%CHILDREN Names in FOLDER, without '.' and '..'.
items = dir(folder);
names = setdiff({items.name},{'.','..'});
end
