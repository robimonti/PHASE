function uiDir = uiRuntime(sourceDir, module, cacheRoot)
%UIRUNTIME Copy a module's HTML interface to a writable per-user folder.
%   UIDIR = phase_project.uiRuntime(SOURCEDIR, MODULE) copies the shared
%   scripts of <installation>/ui/shared (map.js, quality.js), then the files
%   of SOURCEDIR, to <prefdir>/PHASE/ui/<MODULE>, copies the images of
%   <installation>/ui/images to its assets/ subfolder, and returns that
%   folder. A file of SOURCEDIR replaces a shared file of the same name. UIDIR = phase_project.uiRuntime(..., CACHEROOT)
%   uses CACHEROOT instead of <prefdir>/PHASE/ui.
%
%   The installation stays read-only. Generated map tiles (map_tiles/) and
%   live logs (runtime_logs/) are written beside the staged HTML so that
%   uihtml can load them through relative URLs. Shared scripts are copied
%   rather than loaded through "../", which uihtml on Windows does not
%   reliably allow.
%
%   MODULE may only contain lowercase letters, digits, '_' and '-'.

sourceDir = char(string(sourceDir));
module = char(string(module));
if ~isfolder(sourceDir) || isempty(regexp(module,'^[a-z0-9_-]+$','once'))
    error('PHASE:UiRuntimeInvalid','Invalid PHASE UI source or module name.');
end
if nargin < 3 || isempty(cacheRoot)
    cacheRoot = fullfile(prefdir,'PHASE','ui');
end
uiDir = fullfile(char(string(cacheRoot)),module);
ensureFolder(uiDir);
uiRoot = fullfile(phase_project.installationRoot(),'ui');
sharedDir = fullfile(uiRoot,'shared');
imagesDir = fullfile(uiRoot,'images');
if ~isfolder(sharedDir) || ~isfolder(imagesDir)
    error('PHASE:UiRuntimeMissingShared','Shared PHASE UI files are missing: %s',uiRoot);
end
copyFiles(sharedDir,uiDir);
copyFiles(sourceDir,uiDir);
assetsDir = fullfile(uiDir,'assets');
ensureFolder(assetsDir);
copyFiles(imagesDir,assetsDir);
ensureFolder(fullfile(uiDir,'runtime_logs'));
ensureFolder(fullfile(uiDir,'map_tiles'));
if ~isfile(fullfile(uiDir,'index.html'))
    error('PHASE:UiRuntimeMissingHtml','No index.html in %s.',uiDir);
end
end

function copyFiles(sourceDir, targetDir)
%COPYFILES Copy the files (not folders, not dot files) of SOURCEDIR to TARGETDIR.
sourceFiles = dir(sourceDir);
for k = 1:numel(sourceFiles)
    name = sourceFiles(k).name;
    if sourceFiles(k).isdir || startsWith(name,'.'), continue; end
    [ok,message] = copyfile(fullfile(sourceDir,name),fullfile(targetDir,name),'f');
    if ~ok
        error('PHASE:UiRuntimeCopyFailed','Could not stage %s: %s',name,message);
    end
end
end

function ensureFolder(pathValue)
%ENSUREFOLDER Create PATHVALUE if needed; error if that fails.
if isfolder(pathValue), return; end
[ok,message] = mkdir(pathValue);
if ~ok, error('PHASE:UiRuntimeCreateFailed','%s',message); end
end
