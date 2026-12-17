classdef App < handle
    %APP Main PHASE window: project home plus the three workflow modules.
    %   HUB = phase_hub.App(INSTALLROOT) opens the PHASE hub with no project.
    %   HUB = phase_hub.App(INSTALLROOT, PROJECTROOT) also opens the PHASE
    %   project stored in PROJECTROOT.
    %
    %   The hub is a single uifigure with an HTML navigation bar and four
    %   stacked panels:
    %     Home          - project summary and workflow progress
    %     Preprocessing - phase_preprocessing.App embedded in a panel
    %     StaMPS PSI    - phase_stamps.App for the selected dataset
    %     Modeling      - phase_model.App embedded in a panel
    %
    %   Modules are created lazily the first time their section is shown and
    %   are destroyed whenever another project is opened. Project data always
    %   stays in the project folder; INSTALLROOT only provides code and UI.
    %
    %   See also phase_project.open, phase_project.workflowStatus.

    properties (SetAccess = private)
        % --- Window and navigation -------------------------------------
        UIFigure                % Main uifigure
        Navigation              % Top HTML navigation bar (ui/hub/index.html)
        HomeView                % HTML project summary shown in HomeTab
        HomeTab                 % Panel of the Home section
        PreprocessingTab        % Panel of the Preprocessing section
        StampsTab               % Panel of the StaMPS PSI section
        ModelTab                % Panel of the Modeling section
        ActiveSection = 'project' % Name of the visible section

        % --- Module hosts ----------------------------------------------
        PreprocessingHost       % Parent panel of the Preprocessing module
        StampsHost              % Parent panel of the StaMPS module
        ModelHost               % Parent panel of the Modeling module
        StampsDatasetBar        % HTML dataset selector above StampsHost
        StampsPlaceholder       % Label shown when no StaMPS dataset is open

        % --- Embedded module controllers (empty until first use) --------
        PreprocessingApp = []
        StampsApp = []
        ModelApp = []

        % --- Installation, project and dataset state --------------------
        InstallRoot             % Canonical folder of the installed engine
        UiDir                   % Staged copy of ui/hub (writable)
        ProjectRoot = ''        % Canonical root of the open project
        Project = struct()      % Manifest of the open project
        StampsDatasetPaths = {} % Full paths listed in the dataset selector
        SelectedStampsDir = ''  % Dataset chosen in the selector
        CurrentStampsDir = ''   % Dataset loaded in StampsApp
        IsClosing = false       % Guards against re-entrant deletion
        OpeningDialog = []      % Progress dialog shown while a module page loads
        OpeningTimer = []       % Closes OpeningDialog if the page never reports Ready
    end

    %% Public interface
    methods
        function obj = App(installRoot, projectRoot)
            %APP Build the hub window and optionally open a project.
            %   INSTALLROOT defaults to phase_project.installationRoot().
            %   PROJECTROOT is validated before the window is built, so an
            %   invalid project fails fast without leaving a window open.
            if nargin < 1 || isempty(installRoot)
                installRoot = phase_project.installationRoot();
            end
            obj.InstallRoot = char(java.io.File(installRoot).getCanonicalPath());
            if nargin < 2,projectRoot='';end
            [projectRoot,restartResult,restartPath]=phase_hub.restartContext(obj.InstallRoot,projectRoot);
            if ~isempty(projectRoot)
                phase_project.open(projectRoot);
            end
            obj.buildWindow();
            phase_hub.ensurePythonDependencies(obj.InstallRoot,obj.UIFigure);
            if ~isempty(projectRoot)
                obj.openProject(projectRoot);
            else
                obj.updateHome();
            end
            obj.showRestartResult(restartResult,restartPath);
        end

        function openProject(obj, projectRoot)
            %OPENPROJECT Switch the hub to the project in PROJECTROOT.
            %   Reopening the current project does nothing. Switching is
            %   refused while any module is processing; otherwise every
            %   loaded module is closed and the Home section is shown.
            [project, paths] = phase_project.open(projectRoot);
            if strcmp(paths.root,obj.ProjectRoot), return; end
            obj.assertCanSwitchProject();
            obj.unloadModules();
            obj.ProjectRoot = paths.root;
            obj.Project = project;
            obj.UIFigure.Name = ['PHASE · ' char(string(project.name))];
            try
                phase_hub.recentProjects('add',paths.root,project.name);
            catch
                % The list is a convenience: a preference error must not block opening.
            end
            obj.updateHome();
            obj.refreshDatasets();
            obj.showSection('project');
        end

        function refreshDatasets(obj)
            %REFRESHDATASETS Rescan the project for StaMPS datasets.
            %   Datasets are the ASC_*, DSC_* and DES_* folders of the
            %   project's StaMPS area. The current selection is kept when it
            %   still exists; otherwise the first dataset is selected.
            if isempty(obj.ProjectRoot)
                names = {'No project open'};
                paths = {''};
            else
                p = phase_project.paths(obj.ProjectRoot);
                datasets = phase_project.listPsiDatasets(p.stamps);
                names = {datasets.name};
                paths = cellfun(@(name) fullfile(p.stamps,name),names, ...
                    'UniformOutput',false);
                if isempty(names)
                    names = {'No dataset — complete Preprocessing first'};
                    paths = {''};
                end
            end
            previous = obj.SelectedStampsDir;
            obj.StampsDatasetPaths = paths;
            if ~isempty(previous) && any(strcmp(paths,previous))
                obj.SelectedStampsDir = previous;
            else
                obj.SelectedStampsDir = paths{1};
            end
            obj.StampsDatasetBar.Data = struct('view','datasets', ...
                'names',{names},'paths',{paths},'selected',obj.SelectedStampsDir);
            obj.StampsPlaceholder.Text = obj.stampsHelpText();
            obj.updateHome();
        end

        function adoptStampsDataset(obj,pathValue)
            %ADOPTSTAMPSDATASET Follow the StaMPS module to another dataset.
            %   Called by phase_stamps.App when it moves its processing
            %   to an isolated AOI dataset, so the selector stays in sync.
            obj.SelectedStampsDir=pathValue;
            obj.CurrentStampsDir=pathValue;
            obj.refreshDatasets();
        end

        function showSection(obj, name)
            %SHOWSECTION Show a section by name.
            %   NAME is 'project' (or 'home'), 'preprocessing', 'stamps'
            %   (or 'psi') or 'model'. Italian aliases are also accepted.
            switch lower(char(string(name)))
                case {'home','project','progetto'}
                    tab = obj.HomeTab;
                case {'preprocessing','preprocess'}
                    tab = obj.PreprocessingTab;
                case {'stamps','psi'}
                    tab = obj.StampsTab;
                case {'model','modello'}
                    tab = obj.ModelTab;
                otherwise
                    error('PHASE:HubSectionUnknown', ...
                        'Unknown PHASE section: %s',char(string(name)));
            end
            obj.selectSection(tab);
        end

        function offerNextStage(obj, completed)
            %OFFERNEXTSTAGE Ask whether to continue after a finished stage.
            %   COMPLETED is 'preprocessing' or 'stamps'. Modules call this
            %   when a run publishes its products; the user may then jump
            %   to the next workflow section or stay where they are.
            if obj.IsClosing || isempty(obj.UIFigure) || ~isvalid(obj.UIFigure), return; end
            obj.refreshDatasets();
            switch char(string(completed))
                case 'preprocessing'
                    next = 'stamps';
                    label = 'StaMPS PSI';
                    message = ['Preprocessing completed. The StaMPS dataset is ready ' ...
                        'in this project. Continue to StaMPS PSI now?'];
                case 'stamps'
                    next = 'model';
                    label = 'Displacement Modeling';
                    message = ['StaMPS PSI completed and its exports are available. ' ...
                        'Continue to Displacement Modeling now?'];
                otherwise
                    return
            end
            choice = uiconfirm(obj.UIFigure,message,'PHASE workflow', ...
                'Options',{['Open ' label],'Stay here'}, ...
                'DefaultOption',1,'CancelOption',2,'Icon','success');
            if strcmp(choice,['Open ' label]), obj.showSection(next); end
        end

        function delete(obj)
            %DELETE Close every module, then the window. Safe to call twice.
            if obj.IsClosing, return; end
            obj.IsClosing = true;
            try
                if ~isempty(obj.UIFigure) && isvalid(obj.UIFigure)
                    obj.UIFigure.CloseRequestFcn = [];
                end
                obj.closeOpeningDialog();
                obj.unloadModules();
                if ~isempty(obj.UIFigure) && isvalid(obj.UIFigure)
                    obj.UIFigure.UserData = [];
                    delete(obj.UIFigure);
                end
            catch
            end
        end
    end

    methods (Access = private)
        %% Window construction
        function buildWindow(obj)
            %BUILDWINDOW Create the figure, navigation bar and four panels.
            obj.UIFigure = uifigure('Name','PHASE · Workspace', ...
                'Color',[1 1 1], ...
                'Position',centeredPosition(1540,960));
            obj.UIFigure.UserData = obj;
            obj.UIFigure.CloseRequestFcn = @(~,~) obj.requestClose();

            shell = uigridlayout(obj.UIFigure,[2 1]);
            shell.RowHeight = {56,'1x'};
            shell.Padding = [0 0 0 0];
            shell.RowSpacing = 0;
            obj.UiDir = phase_project.uiRuntime( ...
                fullfile(obj.InstallRoot,'ui','hub'),'hub');
            htmlSource = fullfile(obj.UiDir,'index.html');
            if ~isfile(htmlSource)
                error('PHASE:HubViewMissing','The PHASE hub interface is missing: %s',htmlSource);
            end
            obj.Navigation = uihtml(shell,'HTMLSource',htmlSource, ...
                'DataChangedFcn',@(src,event) obj.handleHtmlAction(src,event));
            obj.Navigation.Layout.Row = 1;
            obj.Navigation.Data = struct('view','nav','active','project', ...
                'version',obj.displayVersion(), ...
                'updateEnabled',isfile(fullfile(fileparts(obj.InstallRoot),'install.json')));

            % All four section panels share row 2; only one is visible.
            obj.HomeTab = uipanel(shell,'BorderType','none','BackgroundColor',[1 1 1]);
            obj.PreprocessingTab = uipanel(shell,'BorderType','none','BackgroundColor',[1 1 1]);
            obj.StampsTab = uipanel(shell,'BorderType','none','BackgroundColor',[1 1 1]);
            obj.ModelTab = uipanel(shell,'BorderType','none','BackgroundColor',[1 1 1]);
            panels = {obj.HomeTab,obj.PreprocessingTab,obj.StampsTab,obj.ModelTab};
            for k = 1:numel(panels)
                panels{k}.Layout.Row = 2;
                panels{k}.Layout.Column = 1;
                panels{k}.Visible = ternary(k == 1,'on','off');
            end
            obj.buildHome();
            obj.PreprocessingHost = uipanel(obj.PreprocessingTab, ...
                'BorderType','none','BackgroundColor',[1 1 1], ...
                'Position',[0 0 1480 830]);
            obj.fillTab(obj.PreprocessingTab,obj.PreprocessingHost);
            obj.buildStampsTab();
            obj.ModelHost = uipanel(obj.ModelTab, ...
                'BorderType','none','BackgroundColor',[1 1 1], ...
                'Position',[0 0 1480 830]);
            obj.fillTab(obj.ModelTab,obj.ModelHost);
        end

        function buildHome(obj)
            %BUILDHOME Fill the Home panel with the HTML project summary.
            layout = uigridlayout(obj.HomeTab,[1 1]);
            layout.Padding = [0 0 0 0];
            obj.HomeView = uihtml(layout, ...
                'HTMLSource',fullfile(obj.UiDir,'index.html'), ...
                'DataChangedFcn',@(src,event) obj.handleHtmlAction(src,event));
            obj.HomeView.Layout.Row = 1;
            obj.HomeView.Layout.Column = 1;
        end

        function buildStampsTab(obj)
            %BUILDSTAMPSTAB Create the dataset selector and the module host.
            layout = uigridlayout(obj.StampsTab,[2 1]);
            layout.RowHeight = {48,'1x'};
            layout.Padding = [0 0 0 0];
            layout.RowSpacing = 0;
            obj.StampsDatasetBar = uihtml(layout, ...
                'HTMLSource',fullfile(obj.UiDir,'stamps_dataset.html'), ...
                'DataChangedFcn',@(~,event) obj.handleDatasetAction(event));
            obj.StampsDatasetBar.Layout.Row = 1;
            obj.StampsDatasetBar.Data = struct('view','datasets', ...
                'names',{{'No project open'}},'paths',{{''}},'selected','');
            obj.StampsHost = uipanel(layout,'BorderType','none', ...
                'BackgroundColor',[1 1 1]);
            obj.StampsHost.Layout.Row = 2;
            obj.StampsPlaceholder = uilabel(obj.StampsHost, ...
                'Text','Open a project and select a StaMPS dataset.', ...
                'FontSize',17,'HorizontalAlignment','center', ...
                'FontColor',[0.28 0.34 0.45], ...
                'Position',[260 330 900 90]);
        end

        function fillTab(~,tab,panel)
            %FILLTAB Make PANEL fill TAB through a 1x1 grid layout.
            layout = uigridlayout(tab,[1 1]);
            layout.Padding = [0 0 0 0];
            panel.Parent = layout;
            panel.Layout.Row = 1;
            panel.Layout.Column = 1;
        end

        %% Navigation between sections
        function handleHtmlAction(obj,~,event)
            %HANDLEHTMLACTION Dispatch a button press from the HTML views.
            data = event.Data;
            if ~isstruct(data) || ~isfield(data,'action'), return; end
            action = char(string(data.action));
            switch action
                case 'open'
                    obj.chooseProject();
                case 'recent'
                    obj.openRecentProject(data);
                case 'new'
                    obj.createProject();
                case 'updates'
                    obj.checkForUpdates();
                case {'project','preprocessing','stamps','model'}
                    obj.showSection(action);
            end
        end

        function selectSection(obj,tab)
            %SELECTSECTION Make TAB the only visible panel and activate it.
            %   Workflow sections require an open project.
            if isempty(obj.ProjectRoot) && tab ~= obj.HomeTab
                uialert(obj.UIFigure,'Open or create a PHASE project first.', ...
                    'Project required');
                return
            end
            panels = {obj.HomeTab,obj.PreprocessingTab,obj.StampsTab,obj.ModelTab};
            names = {'project','preprocessing','stamps','model'};
            for k = 1:numel(panels)
                panels{k}.Visible = ternary(panels{k} == tab,'on','off');
                if panels{k} == tab, obj.ActiveSection = names{k}; end
            end
            % Highlight the new section at once: a module may take a few
            % seconds to open behind its progress dialog.
            navigation = obj.Navigation.Data;
            if isstruct(navigation) && isfield(navigation,'active')
                navigation.active = obj.ActiveSection;
                obj.Navigation.Data = navigation;
            end
            obj.activateTab(tab);
            obj.updateHome();
        end

        function activateTab(obj, tab)
            %ACTIVATETAB Create the module behind TAB on first use.
            %   Errors are reported in a dialog so the hub stays usable.
            try
                if tab == obj.PreprocessingTab
                    if isempty(obj.PreprocessingApp) || ~isvalid(obj.PreprocessingApp)
                        obj.PreprocessingApp = obj.openModule('Preprocessing', ...
                            @() phase_preprocessing.App(obj.InstallRoot, ...
                            obj.ProjectRoot,obj.PreprocessingHost));
                    end
                elseif tab == obj.ModelTab
                    if isempty(obj.ModelApp) || ~isvalid(obj.ModelApp)
                        obj.ModelApp = obj.openModule('Displacement Modeling', ...
                            @() phase_model.App(obj.InstallRoot, ...
                            obj.ProjectRoot,obj.ModelHost));
                    end
                elseif tab == obj.StampsTab
                    obj.refreshDatasets();
                    obj.loadStamps();
                else
                    obj.updateHome();
                end
            catch ME
                uialert(obj.UIFigure,ME.message,'Cannot open section');
            end
        end

        function updateHome(obj)
            %UPDATEHOME Push project counters and stage progress to the HTML.
            %   Progress comes from phase_project.workflowStatus, which looks
            %   at published products rather than at visited sections.
            if isempty(obj.HomeView) || ~isvalid(obj.HomeView), return; end
            state = struct('view','home','projectName','', ...
                'projectPath','','inputCount','—', ...
                'datasetCount','—','exportCount','—', ...
                'preprocessingComplete',false,'stampsComplete',false, ...
                'modelComplete',false,'recommended','preprocessing', ...
                'recent',struct('name',{},'path',{},'opened',{},'aoi',{}), ...
                'aoi',[]);
            try
                recent = phase_hub.recentProjects();
                recent = recent(~strcmp({recent.path},obj.ProjectRoot));
                for k = 1:numel(recent)
                    recent(k).aoi = phase_hub.aoiPreview(recent(k).path,obj.UiDir);
                end
                if ~isempty(recent), state.recent = recent; end
            catch
                % Unreadable preference or AOI: show no recent projects.
            end
            if ~isempty(obj.ProjectRoot)
                p = phase_project.paths(obj.ProjectRoot);
                progress = phase_project.workflowStatus(obj.ProjectRoot);
                datasets = phase_project.listPsiDatasets(p.stamps);
                state.projectName = char(string(obj.Project.name));
                state.projectPath = obj.ProjectRoot;
                state.inputCount = countFiles(p.raw);
                state.trackNames = {p.tracks.name};
                state.datasetCount = nnz([datasets.isdir]);
                state.exportCount = countFiles(p.exports,true);
                state.preprocessingComplete = progress.preprocessing;
                state.stampsComplete = progress.stamps;
                state.modelComplete = progress.model;
                state.recommended = progress.recommended;
                try
                    state.aoi = phase_hub.aoiPreview(obj.ProjectRoot,obj.UiDir);
                catch
                    % The thumbnail is optional.
                end
            end
            obj.HomeView.Data = state;
            obj.Navigation.Data = struct('view','nav', ...
                'active',obj.ActiveSection,'version',obj.displayVersion(), ...
                'updateEnabled',isfile(fullfile(fileparts(obj.InstallRoot),'install.json')), ...
                'preprocessingComplete',state.preprocessingComplete, ...
                'stampsComplete',state.stampsComplete, ...
                'modelComplete',state.modelComplete, ...
                'recommended',state.recommended);
        end

        function value = displayVersion(obj)
            %DISPLAYVERSION Version label shown in the navigation bar.
            value = phase_project.displayVersion(obj.InstallRoot);
        end

        %% StaMPS dataset selection
        function handleDatasetAction(obj,event)
            %HANDLEDATASETACTION React to the HTML dataset selector.
            %   Only paths offered by refreshDatasets are accepted.
            data = event.Data;
            if ~isstruct(data) || ~isfield(data,'action'), return; end
            switch char(string(data.action))
                case 'refresh'
                    obj.refreshDatasets();
                case 'select'
                    if ~isfield(data,'path'), return; end
                    selected = char(string(data.path));
                    if ~any(strcmp(obj.StampsDatasetPaths,selected)), return; end
                    obj.SelectedStampsDir = selected;
                    obj.loadStamps();
            end
        end

        function loadStamps(obj)
            %LOADSTAMPS Open the selected dataset in the StaMPS module.
            %   The module is recreated for each dataset. A running StaMPS
            %   job blocks the switch and restores the previous selection.
            if isempty(obj.ProjectRoot), return; end
            selected = obj.SelectedStampsDir;
            if isempty(selected)
                obj.StampsPlaceholder.Visible = 'on';
                return
            end
            if strcmp(selected,obj.CurrentStampsDir) && ...
                    ~isempty(obj.StampsApp) && isvalid(obj.StampsApp)
                return
            end
            if ~isempty(obj.StampsApp) && isvalid(obj.StampsApp)
                if obj.StampsApp.IsRunning
                    obj.SelectedStampsDir = obj.CurrentStampsDir;
                    obj.refreshDatasets();
                    uialert(obj.UIFigure, ...
                        'Wait for StaMPS processing to finish before switching datasets.', ...
                        'Processing in progress');
                    return
                end
                delete(obj.StampsApp);
                obj.StampsApp = [];
            end
            obj.StampsPlaceholder.Visible = 'off';
            try
                [~,datasetName] = fileparts(selected);
                obj.StampsApp = obj.openModule(['StaMPS PSI · ' datasetName], ...
                    @() phase_stamps.App(selected,obj.InstallRoot,obj.StampsHost));
                obj.CurrentStampsDir = selected;
            catch ME
                obj.CurrentStampsDir = '';
                obj.StampsPlaceholder.Text = ['Cannot open dataset: ' ME.message];
                obj.StampsPlaceholder.Visible = 'on';
                rethrow(ME)
            end
        end

        function textValue = stampsHelpText(obj)
            %STAMPSHELPTEXT Placeholder text when no dataset can be shown.
            if isempty(obj.ProjectRoot)
                textValue = 'Open or create a PHASE project.';
            else
                textValue = ['No StaMPS dataset is available yet. Complete ' ...
                    'Preprocessing, then press Refresh.'];
            end
        end

        %% Project management
        function chooseProject(obj)
            %CHOOSEPROJECT Ask for a project folder and open it.
            selected = uigetdir(pwd,'Select a PHASE project');
            if isequal(selected,0), return; end
            try
                obj.openProject(selected);
            catch ME
                uialert(obj.UIFigure,ME.message,'Cannot open project');
            end
        end

        function openRecentProject(obj,data)
            %OPENRECENTPROJECT Open a project picked from the recent list.
            %   Only paths that phase_hub.recentProjects still lists are
            %   accepted.
            if ~isfield(data,'path'), return; end
            selected = char(string(data.path));
            recent = phase_hub.recentProjects();
            if ~any(strcmp({recent.path},selected)), return; end
            try
                obj.openProject(selected);
            catch ME
                uialert(obj.UIFigure,ME.message,'Cannot open project');
            end
        end

        function createProject(obj)
            %CREATEPROJECT Ask for an empty folder, create a project there and open it.
            selected = uigetdir(pwd,'Select an empty folder for the new project');
            if isequal(selected,0), return; end
            try
                obj.assertCanSwitchProject();
                [~,paths] = phase_project.create(selected);
                obj.openProject(paths.root);
            catch ME
                uialert(obj.UIFigure,ME.message,'Cannot create project');
            end
        end

        function assertCanSwitchProject(obj)
            %ASSERTCANSWITCHPROJECT Error if any module is still processing.
            if obj.hasActiveWork()
                error('PHASE:HubBusy', ...
                    'Processing is in progress. Finish or stop it before switching projects.');
            end
        end

        %% In-app updates
        function checkForUpdates(obj)
            %CHECKFORUPDATES Verify/stage an update, then offer a controlled restart.
            try
                if obj.hasActiveWork()
                    uialert(obj.UIFigure,'Finish current processing or downloads before updating.', ...
                        'PHASE is busy','Icon','warning');
                    return
                end
                prefix=fileparts(obj.InstallRoot);
                pending=fullfile(prefix,'pending-update','update.json');
                if isfile(pending)
                    staged=jsondecode(fileread(pending));
                    obj.offerUpdateRestart(char(staged.version));
                    return
                end
                result=obj.runUpdater('check');
                if ~logical(result.updateAvailable)
                    uialert(obj.UIFigure,sprintf('Installed version: %s. No updates available.', ...
                        char(string(result.current))),'PHASE is up to date','Icon','success');
                    return
                end
                choice=uiconfirm(obj.UIFigure,sprintf( ...
                    'PHASE %s is available. Download and verify it now?',char(string(result.available))), ...
                    'PHASE update','Options',{'Download','Cancel'}, ...
                    'DefaultOption','Download','CancelOption','Cancel','Icon','info');
                if ~strcmp(choice,'Download'),return;end
                progress=uiprogressdlg(obj.UIFigure,'Title','PHASE update', ...
                    'Message','Downloading and verifying the release...','Indeterminate','on');
                try
                    prepared=obj.runUpdater('prepare');delete(progress);
                catch ME
                    delete(progress);rethrow(ME)
                end
                if logical(prepared.prepared)
                    obj.offerUpdateRestart(char(string(prepared.version)));
                end
            catch ME
                if startsWith(ME.identifier,'PHASE:Restart')
                    uialert(obj.UIFigure,ME.message,'Restart not started','Icon','warning');
                else
                    uialert(obj.UIFigure,ME.message,'Update unavailable','Icon','error');
                end
            end
        end

        function offerUpdateRestart(obj,version)
            %OFFERUPDATERESTART Successful staging is green, not an error alert.
            choice=uiconfirm(obj.UIFigure,sprintf( ...
                'PHASE %s has been downloaded and verified. Restart to install it.',version), ...
                'Update ready to install','Options',{'Restart and install','Later'}, ...
                'DefaultOption','Later','CancelOption','Later','Icon','success');
            if ~strcmp(choice,'Restart and install'),return;end
            if obj.hasActiveWork()
                error('PHASE:RestartBusy','Finish current processing or downloads before restarting PHASE.');
            end
            choice=uiconfirm(obj.UIFigure,[ ...
                'This closes this MATLAB session, including its workspace and other figures. ' ...
                'Save your other MATLAB work before continuing. PHASE will save its edited settings, ' ...
                'install the update and reopen the same project.'], ...
                'Save other MATLAB work before restarting', ...
                'Options',{'Restart and install','Cancel'}, ...
                'DefaultOption','Cancel','CancelOption','Cancel','Icon','warning');
            if ~strcmp(choice,'Restart and install'),return;end
            if obj.hasActiveWork()
                error('PHASE:RestartBusy','Finish current processing or downloads before restarting PHASE.');
            end
            progress=uiprogressdlg(obj.UIFigure,'Title','Restart PHASE', ...
                'Message','Saving PHASE settings and preparing restart...','Indeterminate','on');
            cleanup=onCleanup(@()closeProgress(progress));
            apps={obj.PreprocessingApp,obj.StampsApp,obj.ModelApp};
            for k=1:numel(apps)
                if ~isempty(apps{k})&&isvalid(apps{k}),apps{k}.saveForRestart();end
            end
            if obj.hasActiveWork()
                error('PHASE:RestartBusy','An operation started while restart was being prepared. MATLAB has not been closed.');
            end
            try
                phase_hub.scheduleRestart(obj.InstallRoot,obj.ProjectRoot);
            catch ME
                % The staged update is applied by the PHASE launcher at the
                % next start, so closing MATLAB still installs it. Only the
                % automatic reopening is lost.
                delete(progress);
                choice=uiconfirm(obj.UIFigure,sprintf([ ...
                    'PHASE could not prepare the automatic restart:\n%s\n\n' ...
                    'The update stays downloaded and verified. It is installed the next ' ...
                    'time PHASE starts. Close MATLAB now, then open PHASE from its shortcut.'], ...
                    ME.message),'Install at next start', ...
                    'Options',{'Close MATLAB','Later'}, ...
                    'DefaultOption','Close MATLAB','CancelOption','Later','Icon','warning');
                if strcmp(choice,'Close MATLAB'),quit;end
                return
            end
            % quit respects MATLAB finish.m; the worker times out without
            % replacing files when the user cancels or MATLAB does not exit.
            quit;
        end

        function showRestartResult(obj,result,pathValue)
            %SHOWRESTARTRESULT Consume the report only after the hub opened.
            if isempty(fieldnames(result)),return;end
            installed=strcmp(phase_project.displayVersion(obj.InstallRoot),result.tag);
            if installed
                titleText='Update installed';icon='success';
                message=sprintf('PHASE %s is ready. Your project has been reopened.',result.tag);
                if isempty(obj.ProjectRoot)
                    message=sprintf('PHASE %s is ready.',result.tag);
                    if ~isempty(result.project),message=[message ' The previous project is no longer available; choose it from the project page.'];end
                end
            else
                titleText='PHASE update';icon='error';
                message=sprintf('%s\n\nRestart log: %s',result.message,result.log);
            end
            uialert(obj.UIFigure,message,titleText,'Icon',icon);
            try,delete(pathValue);catch,end
        end

        function result = runUpdater(obj,action)
            %RUNUPDATER Run phase_update.py ACTION and decode its JSON reply.
            %   ACTION is 'check' or 'prepare'. The Python interpreter is
            %   taken from PHASE_PYTHON, then from %APPDATA%\PHASE\python.txt
            %   on Windows, then from the system PATH.
            prefix = fileparts(obj.InstallRoot);
            python = getenv('PHASE_PYTHON');
            if isempty(python) && ispc
                config = fullfile(getenv('APPDATA'),'PHASE','python.txt');
                if isfile(config), python = strtrim(fileread(config)); end
            end
            if isempty(python)
                if ispc, python = 'python'; else, python = 'python3'; end
            end
            script = fullfile(obj.InstallRoot,'phase_update.py');
            if ~isfile(script)
                error('PHASE:UpdaterMissing','PHASE updater was not found in this installation.');
            end
            command = sprintf('"%s" "%s" %s --prefix "%s"', ...
                python,script,action,prefix);
            [status,output] = system(command);
            try
                result = jsondecode(strtrim(output));
            catch
                error('PHASE:UpdaterResponse','Unexpected updater response: %s',output);
            end
            if status ~= 0
                if isfield(result,'error')
                    error('PHASE:UpdaterFailed','%s',char(string(result.error)));
                end
                error('PHASE:UpdaterFailed','Update failed.');
            end
        end

        %% Module lifecycle
        function active = hasActiveWork(obj)
            %HASACTIVEWORK True while any module runs a job or an ASF download.
            active = ~isempty(obj.PreprocessingApp) && ...
                isvalid(obj.PreprocessingApp) && (obj.PreprocessingApp.IsRunning || obj.PreprocessingApp.UpdateBusy);
            active = active || (~isempty(obj.PreprocessingApp) && ...
                isvalid(obj.PreprocessingApp) && ...
                isstruct(obj.PreprocessingApp.Transfer) && ...
                obj.PreprocessingApp.Transfer.active);
            active = active || (~isempty(obj.StampsApp) && ...
                isvalid(obj.StampsApp) && (obj.StampsApp.IsRunning || obj.StampsApp.AtmosphereBusy));
            active = active || (~isempty(obj.ModelApp) && ...
                isvalid(obj.ModelApp) && obj.ModelApp.IsRunning);
        end

        function unloadModules(obj)
            %UNLOADMODULES Delete every embedded module and reset their state.
            if ~isempty(obj.StampsApp) && isvalid(obj.StampsApp)
                delete(obj.StampsApp);
            end
            obj.StampsApp = [];
            obj.CurrentStampsDir = '';
            if ~isempty(obj.PreprocessingApp) && isvalid(obj.PreprocessingApp)
                delete(obj.PreprocessingApp);
            end
            obj.PreprocessingApp = [];
            if ~isempty(obj.ModelApp) && isvalid(obj.ModelApp)
                delete(obj.ModelApp);
            end
            obj.ModelApp = [];
            if ~isempty(obj.StampsPlaceholder) && isvalid(obj.StampsPlaceholder)
                obj.StampsPlaceholder.Visible = 'on';
            end
        end

        %% Module opening progress
        function app = openModule(obj,label,factory)
            %OPENMODULE Create a module behind a progress dialog.
            %   FACTORY builds the module. The dialog stays until the module
            %   page reports Ready (its PageReady event), or for at most 30 s,
            %   so the user knows the section is still opening.
            obj.closeOpeningDialog();
            obj.OpeningDialog = uiprogressdlg(obj.UIFigure,'Title','PHASE', ...
                'Message',['Opening ' label '…'],'Indeterminate','on');
            drawnow;
            try
                app = factory();
            catch ME
                obj.closeOpeningDialog();
                rethrow(ME)
            end
            if app.IsPageReady
                obj.closeOpeningDialog();
                return
            end
            dialog = obj.OpeningDialog;
            addlistener(app,'PageReady',@(~,~) obj.closeOpeningDialog(dialog));
            obj.OpeningTimer = timer('StartDelay',30,'ExecutionMode','singleShot', ...
                'TimerFcn',@(~,~) obj.closeOpeningDialog(dialog));
            start(obj.OpeningTimer);
        end

        function closeOpeningDialog(obj,dialog)
            %CLOSEOPENINGDIALOG Remove the module opening dialog and its timer.
            %   With DIALOG, do nothing unless it is still the current dialog
            %   (a late Ready of an earlier module must not close a newer one).
            if nargin > 1 && ~isequal(dialog,obj.OpeningDialog), return; end
            if ~isempty(obj.OpeningTimer) && isvalid(obj.OpeningTimer)
                stop(obj.OpeningTimer);
                delete(obj.OpeningTimer);
            end
            obj.OpeningTimer = [];
            if ~isempty(obj.OpeningDialog) && isvalid(obj.OpeningDialog)
                close(obj.OpeningDialog);
            end
            obj.OpeningDialog = [];
        end

        function requestClose(obj)
            %REQUESTCLOSE Window close handler; confirms if work is running.
            if obj.hasActiveWork()
                choice = uiconfirm(obj.UIFigure, ...
                    'Processing is still running. Close PHASE and stop it?', ...
                    'Processing in progress','Options',{'Cancel','Close PHASE'}, ...
                    'DefaultOption','Cancel','CancelOption','Cancel');
                if ~strcmp(choice,'Close PHASE'), return; end
            end
            delete(obj);
        end
    end
end

%% Local helpers
function position = centeredPosition(width,height)
%CENTEREDPOSITION Figure position of WIDTHxHEIGHT centred on the screen.
%   The size is reduced on small screens, never below 1100x760.
screen = get(groot,'ScreenSize');
width = min(width,max(1100,screen(3)-50));
height = min(height,max(760,screen(4)-80));
position = [max(20,(screen(3)-width)/2), ...
    max(30,(screen(4)-height)/2),width,height];
end

function value = ternary(condition,yesValue,noValue)
%TERNARY Return YESVALUE if CONDITION is true, otherwise NOVALUE.
if condition, value = yesValue; else, value = noValue; end
end

function count = countFiles(folder,recursive)
%COUNTFILES Number of files (not folders) in FOLDER, optionally recursive.
%   Returns 0 when FOLDER does not exist.
count = 0;
if ~isfolder(folder), return; end
if nargin >= 2 && recursive
    entries = dir(fullfile(folder,'**','*'));
else
    entries = dir(folder);
end
count = nnz(~[entries.isdir]);
end

function closeProgress(progress)
%CLOSEPROGRESS Release the progress dialog even after the fallback closed it.
if ~isempty(progress) && isvalid(progress)
    delete(progress);
end
end
