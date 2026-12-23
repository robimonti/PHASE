function stack = stackStatus(projectDir,cfg)
%STACKSTATUS Existing Sentinel-1 stack and the images that can extend it.
%   STACK = phase_preprocessing.stackStatus(PROJECTDIR, CFG) reads the
%   data folder of the active track, without changing it. CFG is the
%   configuration shown in the interface. Main fields:
%     exists       a processed stack was found
%     canUpdate    new images can be added; otherwise BLOCKER says why
%     interrupted  products are still set aside by an interrupted update
%     finishStep   step from which an incomplete run must be finished (0:
%                  nothing to finish); FINISHREASON explains it
%     master, dates, first, last, track, pass, swaths, aoi
%     images       images not in the stack: name, path, date, size and
%                  status ('new' or the reason why they are left out)
%     newDates     dates that the update adds
%     settings     values fixed by the stack, as fields of CFG
%     dataset, nextDataset, nextDatasetExists   StaMPS datasets
%
%   See also phase_preprocessing.updateConfig.
stack = struct('exists',false,'canUpdate',false,'blocker','','interrupted',false, ...
    'finishStep',0,'finishReason','','master','','dates',{{}},'first','','last','', ...
    'track',[],'pass','','swaths',{{}},'aoi',zeros(1,0), ...
    'images',repmat(imageTemplate(),0,1),'newDates',{{}},'settings',struct(), ...
    'dataset','','nextDataset','','nextDatasetExists',false);
if ~strcmp(cfg.constellation,'SEN')
    stack.blocker = 'Stack update is available for Sentinel-1 only.'; return
end
folder = phase_preprocessing.dataFolder(projectDir);
hidden = dir(fullfile(folder,'_update_hidden','*','*','*'));
stack.interrupted = any(~ismember({hidden.name},{'.','..'}));
masters = dir(fullfile(folder,'master','*_split_*_Orb.dim'));
slaves = phase_preprocessing.processedDates(folder);
exported = dir(fullfile(folder,'INSAR_*','diff0','*.diff'));
if isempty(masters) || (isempty(slaves) && isempty(exported) && ~stack.interrupted)
    stack.blocker = 'This track has no processed stack yet. Process its first images with Start preprocessing.';
    return
end
stack.exists = true;
token = regexp(masters(1).name,'_(\d{8})T\d{6}_','tokens','once');
if ~isempty(token), stack.master = token{1}; end
stack.swaths = unique(regexp({masters.name},'IW\d','match','once'));
header = productHeader(fullfile(masters(1).folder,masters(1).name));
stack.track = str2double(attribute(header,'REL_ORBIT'));
stack.pass = upper(attribute(header,'PASS'));
stack.dates = unique([{stack.master} slaves]);
stack.first = stack.dates{1}; stack.last = stack.dates{end};
stack.settings = stackSettings(folder,cfg);
stack.aoi = [stack.settings.lon_min stack.settings.lat_min ...
    stack.settings.lon_max stack.settings.lat_max];
if stack.interrupted
    stack.blocker = 'The last update was interrupted while part of the stack was set aside. Restore the stack to continue.';
    return
elseif isempty(slaves)
    stack.blocker = ['The coregistered products of this stack were removed after processing. ' ...
        'An update needs them for the average intensity: process the whole stack again.'];
    return
end
stack.canUpdate = true;
stack.images = localImages(folder,stack);
stack.newDates = unique({stack.images(strcmp({stack.images.status},'new')).date});
stack.newDates = reshape(stack.newDates,1,[]);
stack = datasets(stack,projectDir,folder);
[stack.finishStep,stack.finishReason] = unfinished(folder,stack,cfg);
if stack.finishStep > 0
    stack.settings.generate_lia = stack.settings.generate_lia || cfg.generate_lia;
    stack.settings.generate_coherence = stack.settings.generate_coherence || cfg.generate_coherence;
end
end

function settings = stackSettings(folder,cfg)
%STACKSETTINGS Settings of the last run (project.conf), or those of CFG.
map = {'polarisation','POLARISATION'; 'dem_name','DEMNAME'; 'dem_file','DEMFILE'; ...
    'dem_name_coreg','COREGDTMNAME'; 'dem_file_coreg','COREGDTMFILE'; ...
    'dem_resampling','DEMRESAMPLING'; 'lon_min','LONMIN'; 'lat_min','LATMIN'; ...
    'lon_max','LONMAX'; 'lat_max','LATMAX'};
file = fullfile(folder,'snap2stamps','bin','project.conf'); text = '';
if isfile(file), text = fileread(file); end
settings = struct();
for k = 1:size(map,1)
    name = map{k,1}; settings.(name) = cfg.(name);
    token = regexp(text,['^' map{k,2} '=([^\r\n]*)'],'tokens','once','lineanchors');
    if isempty(token), continue; end
    value = strtrim(token{1});
    if isnumeric(cfg.(name)), value = str2double(value); if isnan(value), continue; end, end
    settings.(name) = value;
end
settings.generate_coherence = ~isempty(dir(fullfile(folder,'coherence','*.tif')));
settings.generate_lia = ~isempty(dir(fullfile(folder,'lia','*.tif')));
end

function images = localImages(folder,stack)
%LOCALIMAGES Images in 'slaves' that are not part of the stack yet.
files = dir(fullfile(folder,'slaves','**','*.zip'));
images = repmat(imageTemplate(),0,1);
for k = 1:numel(files)
    token = regexp(files(k).name,'^S1\w_IW_SLC__\w+_(\d{8})T\d{6}_','tokens','once');
    item = imageTemplate(); item.name = files(k).name;
    item.path = fullfile(files(k).folder,files(k).name); item.sizeBytes = files(k).bytes;
    if isempty(token), item.status = 'Not a Sentinel-1 IW SLC image'; images(end+1,1) = item; continue; end %#ok<AGROW>
    item.date = token{1};
    if ismember(item.date,stack.dates)
        % The source of a processed date normally sits in its date folder.
        [~,parent] = fileparts(files(k).folder);
        if strcmp(parent,item.date), continue; end
        item.status = 'Already in the stack';
    else
        item.status = compatibility(item.path,stack);
    end
    images(end+1,1) = item; %#ok<AGROW>
end
if ~isempty(images), [~,order] = sort({images.date}); images = images(order); end
end

function status = compatibility(pathValue,stack)
%COMPATIBILITY 'new' when the image fits the stack, otherwise the reason.
status = 'new';
try
    info = phase_preprocessing.sentinelImageInfo(pathValue);
catch
    status = 'Damaged or incomplete ZIP: download it again'; return
end
if isempty(info.track) && isempty(info.footprint)
    status = 'Damaged or incomplete ZIP: download it again';
elseif ~isempty(info.track) && ~isnan(stack.track) && info.track ~= stack.track
    status = sprintf('Different track (%d instead of %d)',info.track,stack.track);
elseif ~isempty(info.pass) && ~isempty(stack.pass) && ~strcmp(info.pass,stack.pass)
    status = sprintf('Different orbit direction (%s)',lower(info.pass));
elseif ~isempty(info.polarisations) && ~ismember(stack.settings.polarisation,info.polarisations)
    status = sprintf('No %s polarisation',stack.settings.polarisation);
elseif ~isempty(info.footprint)
    box = stack.aoi([1 2; 3 2; 3 4; 1 4]);
    if ~overlaps(polyshape(info.footprint(1:end-1,:)),polyshape(box))
        status = 'Does not cover the AOI';
    end
end
end

function stack = datasets(stack,projectDir,folder)
%DATASETS StaMPS dataset of the current stack and of the updated one.
product = dir(fullfile(folder,'coreg','*.dim'));
if isempty(product), return; end
product = fullfile(product(1).folder,product(1).name);
track = phase_preprocessing.activeTrack(projectDir);
name = @(dates) phase_preprocessing.datasetName(product,track,label(dates{1}),label(dates{end}));
root = phase_preprocessing.stampsFolder(projectDir);
stack.dataset = name(stack.dates);
if ~isfolder(fullfile(root,stack.dataset)), stack.dataset = ''; end
stack.nextDataset = name(unique([stack.dates stack.newDates]));
stack.nextDatasetExists = isfolder(fullfile(root,stack.nextDataset));
end

function text = label(date)
%LABEL Month of DATE as in the dataset names (Jul19).
text = char(datetime(date,'InputFormat','yyyyMMdd','Format','MMMyy','Locale','en_US'));
end

function [step,reason] = unfinished(folder,stack,cfg)
%UNFINISHED Step from which the last run must be completed, 0 if none.
step = 0; reason = '';
slaves = setdiff(stack.dates,{stack.master});
diffs = dir(fullfile(folder,'INSAR_*','diff0','*.diff'));
missing = setdiff(slaves,regexp({diffs.name},'(?<=_)\d{8}(?=\.)','match','once'));
ifg = dir(fullfile(folder,'ifg','*.dim'));
ifg = regexp({ifg.name},'(?<=_)\d{8}(?=\.)','match','once');
if ~isempty(missing) && all(ismember(missing,ifg))
    step = 4; reason = sprintf('%d date(s) were not exported to StaMPS.',numel(missing)); return
end
coreg = dir(fullfile(folder,'coreg','*.dim'));
average = dir(fullfile(folder,'intensity','*.tif'));
if isempty(average) || max([average.datenum]) < max([coreg.datenum]) - 1/1440
    step = 5; reason = 'The average intensity does not include all the dates.'; return
end
products = {'lia','LIA',stack.settings.generate_lia; ...
    'coherence','coherence',stack.settings.generate_coherence};
for k = 1:size(products,1)
    files = dir(fullfile(folder,products{k,1},'*.tif'));
    if ~products{k,3}, continue; end
    missing = setdiff(slaves,regexp({files.name},'(?<=_)\d{8}(?=_)','match','once'));
    if ~isempty(missing) && all(ismember(missing,ifg))
        step = 6; reason = sprintf('%d date(s) have no %s raster.',numel(missing),products{k,2}); return
    end
end
if isempty(stack.dataset)
    step = 5; if cfg.generate_lia || cfg.generate_coherence, step = 6; end
    reason = 'The last run stopped before creating the StaMPS dataset of the whole period.';
end
end

function text = productHeader(file)
%PRODUCTHEADER Text of a BEAM-DIMAP header, '' when unreadable.
try, text = fileread(file); catch, text = ''; end
end

function value = attribute(header,name)
%ATTRIBUTE Value of a metadata attribute of a BEAM-DIMAP header, or ''.
token = regexp(header,['<MDATTR\s+[^>]*name="' name '"[^>]*>\s*([^<]*?)\s*<'],'tokens','once');
if isempty(token), value = ''; else, value = token{1}; end
end

function item = imageTemplate()
%IMAGETEMPLATE Empty element of the image list.
item = struct('name','','path','','date','','sizeBytes',0,'status','');
end
