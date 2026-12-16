function value = displayVersion(installRoot)
%DISPLAYVERSION Version label shown by the hub and every workflow module.
%   VALUE = phase_project.displayVersion() returns a label such as 'v7.5.0'.
%   VALUE = phase_project.displayVersion(INSTALLROOT) uses the given engine
%   folder instead of the folder containing this package.
%
%   The label is resolved in increasing order of priority:
%     1. the development default written below;
%     2. the tag in phase-release.json, shipped inside update packages;
%     3. the version in ../install.json, written by the updater in managed
%        installations (engine folder named 'engine').
if nargin < 1 || isempty(installRoot)
    installRoot = phase_project.installationRoot();
end
installRoot = char(string(installRoot));
value = 'v7.5.0 dev';

% Update packages carry their release tag with the engine itself.
releaseFile = fullfile(installRoot,'phase-release.json');
if isfile(releaseFile)
    try
        release = readJson(releaseFile);
        if isfield(release,'tag')
            value = releaseLabel(release.tag,value);
        end
    catch
    end
end

% Managed installations record the version applied by the updater.
[~,folderName] = fileparts(installRoot);
if strcmp(folderName,'engine')
    metadata = fullfile(fileparts(installRoot),'install.json');
    if isfile(metadata)
        try
            installed = readJson(metadata);
            if isfield(installed,'version')
                value = releaseLabel(installed.version,value);
            end
        catch
        end
    end
end
end

function value = releaseLabel(candidate,fallback)
%RELEASELABEL Normalise 'X.Y.Z' or 'vX.Y.Z' to 'vX.Y.Z'.
%   Returns FALLBACK when CANDIDATE is not a plain release number.
value = fallback;
candidate = char(string(candidate));
if ~isempty(regexp(candidate,'^v?\d+\.\d+\.\d+$','once'))
    if ~startsWith(candidate,'v'), candidate = ['v' candidate]; end
    value = candidate;
end
end

function value = readJson(pathValue)
%READJSON Decode a JSON file, ignoring a UTF-8 byte order mark.
%   Windows PowerShell 5.1 writes install.json with a BOM, which jsondecode
%   rejects.
text = fileread(pathValue);
if ~isempty(text) && text(1) == char(65279), text(1) = []; end
value = jsondecode(text);
end
