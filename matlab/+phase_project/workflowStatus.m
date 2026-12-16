function status = workflowStatus(projectRoot)
%WORKFLOWSTATUS Which workflow stages of a project are complete.
%   S = phase_project.workflowStatus(PROJECTROOT) returns a struct with
%   logical fields preprocessing, stamps and model, plus 'recommended', the
%   next stage to run ('' when everything is done).
%
%   A stage counts as complete only when its products exist:
%     preprocessing - a StaMPS dataset and an INSAR_* export whose diff0/
%                     and geo/ folders contain files;
%     stamps        - a published export folder with both CSV and XLSX;
%     model         - an output_* run with an XLSX report and
%                     files/mat/PHASEresults.mat.
%   Opening a section or creating an empty folder never marks it complete.

status = struct('preprocessing',false,'stamps',false,'model',false, ...
    'recommended','preprocessing');
if nargin < 1 || isempty(projectRoot), return; end
p = phase_project.paths(projectRoot);

datasets = phase_project.listPsiDatasets(p.stamps);
exports = dir(fullfile(p.preprocessing,'INSAR_*'));
for k = 1:numel(p.tracks) % Any track with a finished stack counts.
    exports = [exports; dir(fullfile(p.preprocessingRoot,p.tracks(k).folder,'INSAR_*'))]; %#ok<AGROW>
end
exports = exports([exports.isdir]);
for k = 1:numel(exports)
    folder = fullfile(exports(k).folder,exports(k).name);
    if ~isempty(datasets) && hasFiles(fullfile(folder,'diff0')) && ...
            hasFiles(fullfile(folder,'geo'))
        status.preprocessing = true;
        break
    end
end

published = dir(p.exports);
published = published([published.isdir] & ...
    ~ismember({published.name},{'.','..'}));
for k = 1:numel(published)
    folder = fullfile(published(k).folder,published(k).name);
    if ~isempty(dir(fullfile(folder,'*.csv'))) && ...
            ~isempty(dir(fullfile(folder,'*.xlsx')))
        status.stamps = true;
        break
    end
end

outputs = dir(fullfile(p.model,'output_*'));
outputs = outputs([outputs.isdir]);
for k = 1:numel(outputs)
    folder = fullfile(outputs(k).folder,outputs(k).name);
    if ~isempty(dir(fullfile(folder,'*.xlsx'))) && ...
            isfile(fullfile(folder,'files','mat','PHASEresults.mat'))
        status.model = true;
        break
    end
end

if ~status.preprocessing
    status.recommended = 'preprocessing';
elseif ~status.stamps
    status.recommended = 'stamps';
elseif ~status.model
    status.recommended = 'model';
else
    status.recommended = '';
end
end

function available = hasFiles(folder)
%HASFILES True if FOLDER exists and contains at least one file.
available = false;
if ~isfolder(folder), return; end
items = dir(folder);
available = any(~[items.isdir]);
end
