function results = resultPreviews(outputDir, uiDir)
%RESULTPREVIEWS Figures of a modelling run, staged for the Model page.
%   RESULTS = phase_model.resultPreviews(OUTPUTDIR, UIDIR) finds the GIF and PNG
%   figures written under OUTPUTDIR (at most 60, figures first), copies
%   them to UIDIR/result_previews so that the HTML page can load them
%   through relative URLs, and returns a struct array with fields
%     title - readable name, e.g. "Average velocity"
%     file  - file name in OUTPUTDIR
%     url   - copy relative to UIDIR, with a version query against caching
%     path  - full path of the original figure
%   Copies from the previous run are removed first. The run folder itself
%   is only read.

results = struct('title',{},'file',{},'url',{},'path',{});
stageDir = fullfile(uiDir,'result_previews');
if isfolder(stageDir), rmdir(stageDir,'s'); end
if isempty(outputDir) || ~isfolder(outputDir), return; end
mkdir(stageDir);

found = [dir(fullfile(outputDir,'**','*.gif')); dir(fullfile(outputDir,'**','*.png'))];
found = found(~[found.isdir]);
if isempty(found), return; end
inFigures = cellfun(@(folder) endsWith(folder,[filesep 'figures']),{found.folder});
order = [find(inFigures) find(~inFigures)];
found = found(order(1:min(end,60)));

stamp = char(datetime('now','Format','yyyyMMddHHmmss'));
for k = 1:numel(found)
    source = fullfile(found(k).folder,found(k).name);
    target = sprintf('%02d_%s',k,regexprep(found(k).name,'[^\w.-]','_'));
    copyfile(source,fullfile(stageDir,target),'f');
    results(end+1) = struct('title',figureTitle(found(k).name), ...
        'file',found(k).name, ...
        'url',['result_previews/' target '?v=' stamp], ...
        'path',source); %#ok<AGROW>
end
end

function value = figureTitle(fileName)
%FIGURETITLE Readable title for a figure written by PHASE Model.
[~,name] = fileparts(fileName);
known = { ...
    'AOI_PS','PS in the area of interest'; ...
    'AOI_context','Area of interest in context'; ...
    'AOI_meanDispl_RAW','Mean displacement (raw)'; ...
    'AOI_AvgVelocity','Average velocity'; ...
    'AOI_uncertainty','Uncertainty'};
hit = strcmp(known(:,1),name);
if any(hit)
    value = known{hit,2};
elseif startsWith(name,'ExtrDispl_')
    value = ['Displacement at ' extractAfter(name,'ExtrDispl_')];
else
    value = strtrim(regexprep(strrep(name,'_',' '),'\s+',' '));
end
end
