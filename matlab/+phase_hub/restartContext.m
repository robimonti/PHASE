function [project,result,pathValue] = restartContext(installRoot,project)
%RESTARTCONTEXT Restore the project recorded by the external update worker.
%   The result is retained until the hub has opened successfully. Explicit
%   project arguments take precedence; source checkouts never consume it.
result=struct();pathValue='';originalProject=project;
[~,name]=fileparts(installRoot);
if ~strcmp(name,'engine'),return;end
prefix=fileparts(installRoot);
if ~isfile(fullfile(prefix,'install.json')),return;end
candidate=fullfile(prefix,'restart-result.json');
if ~isfile(candidate),return;end
try
    text=fileread(candidate);if ~isempty(text)&&text(1)==char(65279),text(1)=[];end
    value=jsondecode(text);
    if ~isstruct(value)||~isscalar(value)||~isfield(value,'schema')|| ...
            ~isequal(value.schema,1)|| ...
            ~all(isfield(value,{'status','project','tag','message','log'}))|| ...
            ~any(strcmp(value.status,{'installed','failed','launch_failed'})),return;end
    fields={'status','project','tag','message','log'};
    for index=1:numel(fields)
        fieldValue=value.(fields{index});
        if ~(ischar(fieldValue)&&(isrow(fieldValue)||isempty(fieldValue))),return;end
    end
    result=value;pathValue=candidate;
    if isempty(project)&&~isempty(value.project)
        if isfile(fullfile(value.project,'phase-project.json'))
            project=char(value.project);
        else
            result.message=[char(value.message) ' The previous project is no longer available; choose it from the project page.'];
        end
    end
catch
    % A damaged optional restart report must not prevent a normal launch.
    result=struct();pathValue='';project=originalProject;
end
end
