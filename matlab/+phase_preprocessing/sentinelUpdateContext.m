function context = sentinelUpdateContext(rootDir)
%SENTINELUPDATECONTEXT Local Sentinel-1 stack used to search for newer images.
%   CONTEXT = phase_preprocessing.sentinelUpdateContext(ROOTDIR)
%   collects the acquisition dates of the master and slaves ZIP files, of
%   the slaves date folders and of the processed stack (whose ZIP files may
%   have been removed). CONTEXT has fields:
%     available    - true if a date and a reference ZIP were found
%     latestDate   - latest local date (yyyymmdd)
%     referenceZip - a local ZIP giving track and frame for the search
%     referenceZips - the same, with the second frame of that date if any
%     localDates   - all local dates
%     message      - text shown in the interface

projectFolder = phase_preprocessing.dataFolder(rootDir);
slavesFolder = fullfile(projectFolder,'slaves');
reference = ''; references = {}; dates = {};

masterFiles = dir(fullfile(projectFolder,'master','*.zip'));
slaveFiles = dir(fullfile(slavesFolder,'**','*.zip'));
allFiles = [masterFiles; slaveFiles];
for k = 1:numel(allFiles)
    pathValue = fullfile(allFiles(k).folder,allFiles(k).name);
    token = regexp(allFiles(k).name,'_(\d{8})T\d{6}_','tokens','once');
    if ~isempty(token), dates{end+1} = token{1}; end %#ok<AGROW>
    if isempty(reference), reference = pathValue; end
end

directories = dir(slavesFolder);
for k = 1:numel(directories)
    if directories(k).isdir && ~isempty(regexp(directories(k).name,'^\d{8}$','once'))
        dates{end+1} = directories(k).name; %#ok<AGROW>
    end
end
masters = dir(fullfile(projectFolder,'master','*_split_*_Orb.dim'));
if ~isempty(masters)
    scene = extractBefore(masters(1).name,'_split_');
    token = regexp(scene,'_(\d{8})T\d{6}_','tokens','once');
    dates = [dates token phase_preprocessing.processedDates(projectFolder)];
    % The search only needs the scene name of the master.
    if isempty(reference), reference = fullfile(projectFolder,'master',[scene '.zip']); end
end
dates = unique(dates);
if isempty(dates), latest = ''; else
    values = datetime(dates,'InputFormat','yyyyMMdd'); latest = datestr(max(values),'yyyymmdd');
end
if ~isempty(reference)
    % Two frames per date: the search must look for both.
    references = {reference};
    token = regexp(reference,'_(\d{8})T\d{6}_[^/\\]*$','tokens','once');
    if ~isempty(token)
        same = allFiles(contains({allFiles.name},['_' token{1} 'T']));
        references = unique([references fullfile({same.folder},{same.name})]);
    end
end
available = ~isempty(latest) && ~isempty(reference);
if isempty(latest), message = 'No local Sentinel-1 acquisition date is available.';
elseif isempty(reference), message = 'A reference Sentinel-1 ZIP could not be found.';
else, message = sprintf('Search newer acquisitions after %s using %s.',latest,basename(reference)); end
context = struct('available',available,'latestDate',latest,'referenceZip',reference, ...
    'referenceZips',{references}, ...
    'localDates',{dates},'message',message);
end

function value = basename(pathValue)
%BASENAME File name and extension of PATHVALUE.
[name,base,ext] = fileparts(pathValue); %#ok<ASGLU>
value = [base ext];
end
