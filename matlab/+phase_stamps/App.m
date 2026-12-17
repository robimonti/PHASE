classdef App < handle
    %APP Controller of the StaMPS PSI user interface.
    %   APP = phase_stamps.App(WORKDIR, INSTALLROOT) opens the StaMPS
    %   module in its own window for the dataset folder WORKDIR (an
    %   ASC_*/DES_* folder created by Preprocessing). INSTALLROOT is the
    %   PHASE installation; the interface comes from INSTALLROOT/ui/stamps.
    %   APP = phase_stamps.App(WORKDIR, INSTALLROOT, PARENT) embeds the
    %   interface in the container PARENT (used by the PHASE hub).
    %
    %   The interface is an HTML page shown in a uihtml component. The page
    %   sends events handled by onHtmlEvent; this class answers by pushing
    %   the full state with sendState. The processing itself is done by
    %   phase_stamps.runProcessing through a ProcessingContext.
    %   Besides the configuration and the run, the app manages the map of
    %   the PSI area, the radar-grid diagnostic map, the time-series
    %   picker (a MATLAB panel over the page) and the export tools: a new
    %   reference area and the unwrapping check, which write derived exports
    %   next to the run's export.
    %
    %   The configuration is stored as input_StaMPS.mat in the dataset
    %   folder. Values detected from the data are shown as unsaved changes;
    %   Start saves them automatically.
    %
    %   See also phase_stamps.runProcessing,
    %   phase_stamps.ProcessingContext, phase_hub.App.

    events
        PageReady               % The HTML page has loaded and received the state
    end

    properties (SetAccess = private)
        IsPageReady = false     % True once the HTML page has reported Ready
        RestartSaveState = ''   % Acknowledgement from the live HTML page
        RestartSaveToken = ''   % Reject replies from a cancelled/older request
        RestartSaveError = ''   % Validation error; restart must remain cancelled
        % --- User interface ---------------------------------------------
        UIFigure                % Figure hosting the interface
        HTML                    % uihtml component with the page
        HostContainer           % Container the interface is placed in
        ContentGrid             % 1x1 grid holding HTML inside the container
        OwnsFigure = true       % False when embedded in the hub

        % --- Folders and configuration -----------------------------------
        WorkDir                 % StaMPS dataset folder
        InstallRoot             % PHASE installation folder
        UiDir                   % Writable copy of the HTML interface
        Config                  % Configuration shown in the interface
        SavedConfig             % Configuration last saved to disk
        AutoDetectedFields = {} % Fields filled in from the data

        % --- Run state and logs ------------------------------------------
        Logs = {}               % Log entries (time, message)
        Status = 'idle'         % idle | saved | running | success | error
        StatusDetail = 'Ready'  % Text shown next to the status
        IsDirty = false         % Visible configuration differs from saved one
        IsRunning = false       % A run is in progress
        LiveLogFile = ''        % Command-window diary of the current run
        LiveLogUrl = ''         % Same file, relative to the HTML page
        DiaryActive = false     % The diary is recording

        % --- TS Points page ------------------------------------------------
        TsPickerCache = []      % Series of the page (folder, file date, data)

        % --- Maps ----------------------------------------------------------
        MapTileBusy = false     % A satellite-tile download is in progress
        GridMapSource = []      % Cached radar-grid diagnostics
        GridMapBusy = false     % A radar-grid map operation is running

        % --- Atmospheric assessment -----------------------------------------
        AtmosphereBusy = false  % A load, comparison or export is running
        AtmosphereCache = []    % Report of compareAtmosphere for this folder

        % --- Export tools (reference area, unwrapping check) -----------------
        SeriesCache = []        % Last export read (path, file date, series)
        ExportToolBusy = false  % An export-tool operation is running
        UnwrapSnapshot = []     % Exact detection/source shown for correction
    end

    methods
        function obj = App(workDir, installRoot, parent)
            %APP Load and auto-complete the configuration, then build the interface.
            obj.WorkDir = char(java.io.File(workDir).getCanonicalPath());
            obj.InstallRoot = char(java.io.File(installRoot).getCanonicalPath());
            obj.UiDir = phase_project.uiRuntime( ...
                fullfile(obj.InstallRoot,'ui','stamps'),'stamps');

            [loaded, info] = phase_stamps.loadConfig(obj.WorkDir);
            obj.SavedConfig = loaded;
            [detected, fields, messages] = ...
                phase_stamps.autoDetectConfig(loaded, obj.WorkDir);
            obj.Config = detected;
            obj.AutoDetectedFields = fields;
            obj.IsDirty = ~phase_stamps.configsEqual( ...
                obj.Config, obj.SavedConfig) || ~info.exists;

            if nargin >= 3 && ~isempty(parent)
                obj.OwnsFigure = false;
                obj.HostContainer = parent;
                obj.UIFigure = ancestor(parent,'figure');
            else
                obj.UIFigure = uifigure('Name', 'PHASE · StaMPS', ...
                    'Color', [0.025 0.039 0.075], ...
                    'Position', centeredPosition(1440, 900));
                % The figure keeps the standalone controller alive.
                obj.UIFigure.UserData = obj;
                obj.UIFigure.CloseRequestFcn = @(~,~) delete(obj);
                obj.HostContainer = obj.UIFigure;
            end
            grid = uigridlayout(obj.HostContainer, [1 1]);
            obj.ContentGrid = grid;
            grid.Padding = [0 0 0 0];
            uiPath = fullfile(obj.UiDir,'index.html');
            obj.HTML = uihtml(grid, 'HTMLSource', uiPath);
            obj.HTML.Layout.Row = 1;
            obj.HTML.Layout.Column = 1;
            obj.HTML.HTMLEventReceivedFcn = @(~,event) obj.onHtmlEvent(event);
            obj.configureLiveLog();

            for k = 1:numel(messages)
                obj.appendLog(messages{k});
            end
            if ~info.exists
                obj.appendLog(['No input_StaMPS.mat was found. PHASE loaded an initial ', ...
                    'configuration: review the detected values, select the StaMPS ', ...
                    'installation folder and press Save to create it.']);
            end
            if ~isempty(info.migratedFields)
                obj.appendLog(['Legacy input migrated in memory: ' ...
                    strjoin(info.migratedFields, ', ') '. Press Save to persist.']);
                obj.IsDirty = true;
            end
            obj.StatusDetail = ternary(obj.IsDirty, ...
                'Review detected values; Start will save them automatically', ...
                'Configuration loaded');
            drawnow;
            obj.sendState();
        end

        function appendLog(obj, message)
            %APPENDLOG Add a timestamped line to the log, the console and the page.
            message = char(string(message));
            timestamp = char(datetime('now', 'Format', 'HH:mm:ss'));
            entry = struct('time', timestamp, 'message', message);
            obj.Logs{end+1} = entry;
            fprintf('[PHASE StaMPS %s] %s\n', timestamp, message);
            if ~isempty(obj.HTML) && isvalid(obj.HTML)
                try
                    sendEventToHTMLSource(obj.HTML, 'PhaseLog', entry);
                    drawnow limitrate
                catch
                end
            end
            if contains(message,'Data preparation finished')
                obj.sendState(); % Patch folders now exist; publish their total.
            end
        end

        function openTsPicker(obj)
            %OPENTSPICKER Show the TS Points page.
            %   Also called by the processing context during a run.
            if ~isempty(obj.HTML) && isvalid(obj.HTML)
                sendEventToHTMLSource(obj.HTML,'TsPickerShow',struct());
            end
        end

        function saveForRestart(obj)
            %SAVEFORRESTART Ask the live page for its latest unsaved form values.
            if obj.IsRunning
                error('PHASE:RestartBusy','Finish current processing before restarting PHASE.');
            end
            if ~obj.IsPageReady,return;end
            obj.RestartSaveState='waiting';obj.RestartSaveError='';
            obj.RestartSaveToken=char(java.util.UUID.randomUUID());
            sendEventToHTMLSource(obj.HTML,'SaveForRestart',struct('requestId',obj.RestartSaveToken));
            started=tic;
            while strcmp(obj.RestartSaveState,'waiting')&&toc(started)<10
                drawnow;pause(0.02);
            end
            if ~strcmp(obj.RestartSaveState,'saved')
                obj.RestartSaveState='failed';obj.RestartSaveToken='';
                detail=obj.RestartSaveError;
                if isempty(detail),detail='The page did not confirm its settings were saved.';end
                error('PHASE:RestartSaveFailed','%s MATLAB has not been closed.',detail);
            end
        end

        function delete(obj)
            %DELETE Stop the diary and remove the interface.
            obj.endLiveDiary();
            try
                if obj.OwnsFigure && ~isempty(obj.UIFigure) && isvalid(obj.UIFigure)
                    obj.UIFigure.CloseRequestFcn = [];
                    obj.UIFigure.UserData = [];
                    delete(obj.UIFigure);
                elseif ~obj.OwnsFigure
                    if ~isempty(obj.ContentGrid) && isvalid(obj.ContentGrid)
                        delete(obj.ContentGrid);
                    end
                end
            catch
            end
        end
    end

    methods (Access = private)
        %% Interface events
        function markPageReady(obj)
            %MARKPAGEREADY Record the first Ready of the page and notify listeners.
            if obj.IsPageReady, return; end
            obj.IsPageReady = true;
            notify(obj,'PageReady');
        end

        function onHtmlEvent(obj, event)
            %ONHTMLEVENT Dispatch an event sent by the HTML page.
            %   Errors are logged and shown in a dialog; the app stays usable.
            try
                name = char(string(event.HTMLEventName));
                payload = event.HTMLEventData;
            catch ME
                obj.appendLog(['Malformed HTML event: ' ME.message]);
                return
            end

            % While an atmospheric comparison runs (it can take minutes and
            % keeps MATLAB busy), other actions would race with it. Map tiles
            % stay allowed; everything else gets a "please wait" answer.
            if obj.AtmosphereBusy && ~strcmpi(name,'maptilesrequested')
                obj.replyBusy(name);
                return
            end
            try
                switch lower(name)
                    case 'saveforrestart'
                        if ~strcmp(obj.RestartSaveState,'waiting')||~isfield(payload,'requestId')|| ...
                                ~strcmp(char(payload.requestId),obj.RestartSaveToken),return;end
                        try
                            dirty=isfield(payload,'dirty')&&logical(payload.dirty);
                            if dirty||obj.IsDirty,obj.saveFromPayload(payload);end
                            obj.RestartSaveState='saved';
                        catch ME
                            obj.RestartSaveError=ME.message;
                            obj.RestartSaveState='failed';
                        end
                    case 'ready'
                        obj.sendState();
                        obj.markPageReady();
                    case 'refreshpsimap'
                        if obj.IsRunning,return;end
                        obj.updateFromPayload(payload);
                        obj.refreshPsiMap();
                    case 'maptilesrequested'
                        obj.cachePsiTiles(payload);
                    case 'cdsopenlink'
                        obj.openCdsPage(payload);
                    case 'cdssetup'
                        if obj.IsRunning && ~strcmp(char(string(payload.action)),'status')
                            sendEventToHTMLSource(obj.HTML,'CdsSetupData',struct('ok',false, ...
                                'stage','verify','message','Wait for the processing to finish, then retry.'));
                            return
                        end
                        obj.cdsOperation(payload);
                    case {'atmosphereload','atmospherecompare','atmosphereexport'}
                        obj.atmosphereOperation(lower(name),payload);
                    case 'refreshgridmap'
                        obj.updateGridMap(payload);
                    case 'exportgridmap'
                        obj.exportGridMap(payload);
                    case 'opengridexports'
                        openFolder(fullfile(obj.WorkDir,'EXPORT'));
                    case 'referenceload'
                        obj.referenceOperation('load',payload);
                    case 'referencepreview'
                        obj.referenceOperation('preview',payload);
                    case 'referencecandidates'
                        obj.referenceOperation('candidates',payload);
                    case 'referencecreate'
                        obj.referenceOperation('create',payload);
                    case 'unwrapload'
                        obj.unwrapOperation('load',payload);
                    case 'unwrapdetect'
                        obj.unwrapOperation('detect',payload);
                    case 'unwrapcreate'
                        obj.unwrapOperation('create',payload);
                    case 'load'
                        obj.loadFromDisk();
                    case 'save'
                        obj.saveFromPayload(payload);
                    case 'start'
                        if obj.GridMapBusy
                            obj.appendLog('Wait for the radar-grid map operation to finish before starting processing.');
                        else
                            obj.startFromPayload(payload);
                        end
                    case 'browse'
                        obj.browseFromPayload(payload);
                    case 'tspicker'
                        obj.tsPickerOperation(payload);
                    case 'openworkdir'
                        openFolder(obj.WorkDir);
                    case 'openerrorlog'
                        errorLog = fullfile(obj.WorkDir, 'PHASE_StaMPS_error.log');
                        if exist(errorLog, 'file') == 2
                            openFile(errorLog);
                        else
                            obj.showError('Error log not found', ...
                                'No PHASE_StaMPS_error.log exists in this processing folder.');
                        end
                    otherwise
                        obj.appendLog(['Unknown interface event: ' name]);
                end
            catch ME
                obj.IsRunning = false;
                obj.Status = 'error';
                obj.StatusDetail = ME.message;
                obj.appendLog(['Interface action failed [' ME.identifier ']: ' ME.message]);
                obj.showError('PHASE StaMPS', ME.message);
                obj.sendState();
            end
        end

        %% Configuration
        function loadFromDisk(obj)
            %LOADFROMDISK Reload input_StaMPS.mat and auto-detect missing values.
            if obj.IsRunning, return; end
            [loaded, info] = phase_stamps.loadConfig(obj.WorkDir);
            [detected, fields, messages] = ...
                phase_stamps.autoDetectConfig(loaded, obj.WorkDir);
            obj.SavedConfig = loaded;
            obj.Config = detected;
            obj.AutoDetectedFields = fields;
            obj.IsDirty = ~phase_stamps.configsEqual(loaded, detected) || ...
                ~isempty(info.migratedFields) || ~info.exists;
            obj.Status = 'idle';
            obj.StatusDetail = ternary(obj.IsDirty, ...
                'Loaded; detected or migrated values will be saved on Start', ...
                'Configuration loaded from input_StaMPS.mat');
            if info.exists
                obj.appendLog(['Loaded configuration: ' info.path]);
            else
                obj.appendLog(['No input_StaMPS.mat was found. Initial values are ready; ', ...
                    'press Save to create ' info.path '.']);
            end
            for k = 1:numel(messages), obj.appendLog(messages{k}); end
            obj.sendState();
        end

        function saveFromPayload(obj, payload)
            %SAVEFROMPAYLOAD Validate and save the configuration sent by the page.
            if obj.IsRunning, return; end
            candidate = obj.configFromPayload(payload);
            [errors, warnings] = phase_stamps.validateConfig(candidate, false);
            if ~isempty(errors)
                error('PHASE_StaMPS:invalidConfiguration', '%s', strjoin(errors, newline));
            end
            candidate = obj.routePsiDataset(candidate);
            phase_stamps.saveConfig(obj.WorkDir, candidate);
            obj.Config = candidate;
            obj.SavedConfig = candidate;
            obj.IsDirty = false;
            obj.Status = 'saved';
            obj.StatusDetail = 'Configuration saved and ready to start';
            obj.appendLog(['Saved configuration: ' fullfile(obj.WorkDir, 'input_StaMPS.mat')]);
            for k = 1:numel(warnings), obj.appendLog(['Warning: ' warnings{k}]); end
            obj.sendState();
        end

        function browseFromPayload(obj, payload)
            %BROWSEFROMPAYLOAD Choose a folder for the StaMPS installation or project path.
            if obj.IsRunning, return; end
            obj.updateFromPayload(payload);
            if ~isstruct(payload) || ~isfield(payload, 'field')
                error('PHASE_StaMPS:missingBrowseField', 'Browse action has no target field.');
            end
            fieldName = char(string(payload.field));
            if ~any(strcmp(fieldName, {'installation_folder','project_path'}))
                error('PHASE_StaMPS:invalidBrowseField', 'Unsupported path field: %s', fieldName);
            end
            startFolder = obj.WorkDir;
            if isfield(obj.Config, fieldName) && isfolder(obj.Config.(fieldName))
                startFolder = obj.Config.(fieldName);
            end
            selected = uigetdir(startFolder, ['Select ' strrep(fieldName, '_', ' ')]);
            if ~isequal(selected, 0)
                obj.Config.(fieldName) = selected;
                obj.IsDirty = true;
                obj.Status = 'idle';
                obj.StatusDetail = 'Unsaved changes';
                obj.sendState();
            end
        end

        function updateFromPayload(obj, payload)
            %UPDATEFROMPAYLOAD Accept edits from the page without saving them.
            obj.Config = obj.configFromPayload(payload);
            obj.IsDirty = isempty(obj.SavedConfig) || ...
                ~phase_stamps.configsEqual(obj.Config, obj.SavedConfig);
        end

        function cfg = configFromPayload(obj, payload)
            %CONFIGFROMPAYLOAD Configuration contained in an event payload.
            if ~isstruct(payload) || ~isfield(payload, 'config')
                error('PHASE_StaMPS:missingConfig', 'The interface did not send a configuration.');
            end
            cfg = phase_stamps.uiToConfig(payload.config, obj.Config);
        end

        function candidate = routePsiDataset(obj,candidate)
            %ROUTEPSIDATASET Switch to the dataset folder of the selected PSI area.
            %   A PSI area smaller than the full dataset is processed in its own
            %   folder (see psiAreaWorkDir); the hub is told about the new folder.
            [target,candidate] = phase_stamps.psiAreaWorkDir(obj.WorkDir,candidate);
            target=char(java.io.File(target).getCanonicalPath());
            if strcmp(target,obj.WorkDir),return;end
            if ~isfolder(target),mkdir(target);end
            obj.WorkDir=target;
            obj.GridMapSource=[];
            obj.AtmosphereCache=[];
            obj.SavedConfig=[];obj.IsDirty=true;
            obj.configureLiveLog();
            obj.appendLog(['PSI dataset selected: ' target]);
            if ~obj.OwnsFigure && isa(obj.UIFigure.UserData,'phase_hub.App')
                obj.UIFigure.UserData.adoptStampsDataset(target);
            end
        end

        %% Processing run
        function startFromPayload(obj, payload)
            %STARTFROMPAYLOAD Save if needed, prepare the runtime and run StaMPS.
            %   After a successful run the exports are copied to the project and the
            %   next stage is offered.
            if obj.IsRunning, return; end
            obj.AtmosphereCache=[];
            candidate = obj.configFromPayload(payload);
            [errors, warnings] = phase_stamps.validateConfig(candidate, true);
            if ~isempty(errors)
                error('PHASE_StaMPS:invalidConfiguration', '%s', strjoin(errors, newline));
            end
            candidate = obj.routePsiDataset(candidate);
            savedBeforeRun = obj.IsDirty || ~isfile(fullfile(obj.WorkDir,'input_StaMPS.mat')) || ...
                isempty(obj.SavedConfig) || ...
                ~phase_stamps.configsEqual(candidate, obj.SavedConfig);
            if savedBeforeRun
                phase_stamps.saveConfig(obj.WorkDir, candidate);
                obj.SavedConfig = candidate;
                obj.IsDirty = false;
            end

            runtimeMessages = phase_stamps.prepareRuntime(candidate);
            compatibility = phase_stamps.repairStaMPSCompatibility( ...
                candidate.installation_folder);
            if compatibility.changed
                runtimeMessages{end+1} = compatibility.message;
            end
            obj.Config = candidate;
            obj.IsRunning = true;
            obj.Status = 'running';
            obj.StatusDetail = sprintf('Running StaMPS steps %s to %s', ...
                candidate.stamps_first_step, candidate.stamps_last_step);
            obj.Logs = {};
            obj.beginLiveDiary();
            diaryCleanup = onCleanup(@() obj.endLiveDiary()); %#ok<NASGU>
            obj.sendState();
            if savedBeforeRun
                obj.appendLog('Configuration automatically saved before processing.');
            end
            for k = 1:numel(warnings), obj.appendLog(['Warning: ' warnings{k}]); end
            for k = 1:numel(runtimeMessages), obj.appendLog(runtimeMessages{k}); end
            obj.appendLog(sprintf('Starting StaMPS steps %s -> %s in %s', ...
                candidate.stamps_first_step, candidate.stamps_last_step, obj.WorkDir));
            drawnow;

            adapter = phase_stamps.ProcessingContext(obj, candidate);
            obj.GridMapSource=[];
            obj.AtmosphereCache=[];
            try
                result = phase_stamps.runProcessing(adapter);
            catch ME
                result = struct('ok', false, 'message', ME.message, ...
                    'identifier', ME.identifier);
                obj.appendLog(['Processing engine failed before its internal error handler [' ...
                    ME.identifier ']: ' ME.message]);
            end
            if result.ok
                try
                    published = phase_stamps.publishExports(obj.WorkDir);
                    if ~isempty(published)
                        obj.appendLog(['Project exports available in ' published]);
                    end
                catch ME
                    result = struct('ok',false,'message',ME.message, ...
                        'identifier',ME.identifier);
                    obj.appendLog(['Could not publish project exports: ' ME.message]);
                end
            end
            obj.IsRunning = false;
            if result.ok
                obj.Status = 'success';
                obj.StatusDetail = 'StaMPS processing completed';
            else
                obj.Status = 'error';
                obj.StatusDetail = result.message;
            end
            clear diaryCleanup
            obj.sendState();
            if result.ok
                obj.offerModelLaunch();
            end
        end

        function offerModelLaunch(obj)
            %OFFERMODELLAUNCH Offer Displacement Modeling once StaMPS has finished.
            if ~obj.OwnsFigure && isa(obj.UIFigure.UserData,'phase_hub.App')
                obj.UIFigure.UserData.offerNextStage('stamps');
            else
                uialert(obj.UIFigure, ...
                    'StaMPS PSI completed. Open Displacement Modeling from the PHASE hub when ready.', ...
                    'StaMPS PSI completed','Icon','success');
            end
        end

        %% Maps
        function refreshPsiMap(obj)
            %REFRESHPSIMAP Send the dataset footprint and PSI area to the map.
            try
                data=phase_stamps.psiAreaMap(obj.Config);
            catch ME
                data=struct('footprints',{{}},'coastlines',{{}},'message',ME.message);
            end
            sendEventToHTMLSource(obj.HTML,'PsiMap',data);
        end

        function updateGridMap(obj,payload)
            %UPDATEGRIDMAP Send the radar-grid diagnostic map for the requested view.
            if obj.IsRunning||obj.GridMapBusy,return;end
            obj.GridMapBusy=true;cleanup=onCleanup(@()obj.finishGridMapOperation()); %#ok<NASGU>
            try
                if isempty(obj.GridMapSource)|| ...
                        (isfield(payload,'refresh')&&payload.refresh)
                    obj.GridMapSource=phase_stamps.exportGridDiagnostics( ...
                        obj.WorkDir,obj.SavedConfig,@(m)obj.appendLog(m),struct('interactiveOnly',true));
                end
                data=phase_stamps.radarGridMap(obj.GridMapSource,payload);
            catch ME
                data=struct('available',false,'message',ME.message);
                obj.appendLog(['Radar-grid map unavailable: ' ME.message]);
            end
            sendEventToHTMLSource(obj.HTML,'RadarGridMap',data);
        end

        function exportGridMap(obj,payload)
            %EXPORTGRIDMAP Export the radar-grid maps (PNG, FIG) and candidate CSV.
            if obj.IsRunning||obj.GridMapBusy,return;end
            obj.GridMapBusy=true;cleanup=onCleanup(@()obj.finishGridMapOperation()); %#ok<NASGU>
            try
                if isempty(obj.GridMapSource)
                    obj.GridMapSource=phase_stamps.exportGridDiagnostics( ...
                        obj.WorkDir,obj.SavedConfig,[],struct('interactiveOnly',true));
                end
                view=phase_stamps.radarGridMap(obj.GridMapSource,payload);
                phase_stamps.exportGridDiagnostics(obj.WorkDir,obj.SavedConfig, ...
                    @(m)obj.appendLog(m),struct('bounds',view.bounds));
                phase_stamps.publishExports(obj.WorkDir);
                message='Exported PNG and editable FIG maps for the current extent, plus the complete candidate CSV.';
                sendEventToHTMLSource(obj.HTML,'RadarGridExport',struct('ok',true,'message',message));
                obj.appendLog(message);
            catch ME
                sendEventToHTMLSource(obj.HTML,'RadarGridExport',struct('ok',false,'message',ME.message));
                obj.appendLog(['Radar-grid export failed: ' ME.message]);
            end
        end

        function finishGridMapOperation(obj)
            %FINISHGRIDMAPOPERATION Clear the busy flag of the radar-grid map.
            if isvalid(obj),obj.GridMapBusy=false;end
        end

        %% Export tools: reference area and unwrapping check
        function referenceOperation(obj,action,payload)
            %REFERENCEOPERATION Load, preview, suggest or create a new reference.
            %   ACTION is load, preview, candidates or create; PAYLOAD.source
            %   names the export to work on. Answers with ReferenceData.
            data=struct('action',action,'ok',true,'message','');
            if ~obj.beginExportTool('ReferenceData',data),return;end
            cleanup=onCleanup(@()obj.finishExportTool()); %#ok<NASGU>
            try
                [series,source]=obj.exportSeries(payload,strcmp(action,'load'));
                data.source=source;
                switch action
                    case 'load'
                        data.points=exportPoints(series,40000);
                        data.velocityLimit=max(1,prctile(abs(series.velocity),98));
                        data.current=struct('centerLonLat',obj.SavedConfig.ref_centre_lonlat(:)', ...
                            'radiusM',obj.SavedConfig.ref_radius);
                        data.message=sprintf('%d PS loaded from %s.',numel(series.lon),source);
                    case 'preview'
                        [~,info]=phase_stamps.rereference(series,referenceArea(payload), ...
                            referenceOptions(payload));
                        data.preview=referenceSummary(series,info);
                    case 'candidates'
                        [candidates,sensitivity]=phase_stamps.referenceCandidates(series, ...
                            payloadNumber(payload,'radiusM',200),3);
                        data.candidates=candidates;
                        data.sensitivity=sensitivity;
                        if isempty(candidates)
                            data.message='No area with enough PS for this radius: enlarge the radius.';
                        end
                    case 'create'
                        result=phase_stamps.createReferencedExport(obj.WorkDir,source, ...
                            referenceArea(payload),referenceOptions(payload));
                        data.preview=referenceSummary(series,result.info);
                        data.created=rmfield(result,'info');
                        data.message=sprintf('Created %s (the source export is unchanged).',result.name);
                        obj.logCreatedExport(result);
                end
            catch ME
                data.ok=false;
                data.message=ME.message;
                obj.appendLog(['Reference area: ' ME.message]);
            end
            obj.finishExportTool();
            sendEventToHTMLSource(obj.HTML,'ReferenceData',data);
            obj.sendState();
        end

        function unwrapOperation(obj,action,payload)
            %UNWRAPOPERATION Detect unwrapping jumps or write a corrected export.
            %   ACTION is load (PS of the export, to frame the map), detect
            %   or create; PAYLOAD.source names the export,
            %   PAYLOAD.clusterRadiusM and minClusterPoints tune the
            %   detection and PAYLOAD.groups lists the groups to correct.
            %   Answers with UnwrapData.
            data=struct('action',action,'ok',true,'message','');
            if ~obj.beginExportTool('UnwrapData',data),return;end
            cleanup=onCleanup(@()obj.finishExportTool()); %#ok<NASGU>
            try
                [series,source]=obj.exportSeries(payload,any(strcmp(action,{'load','detect'})));
                data.source=source;
                options=unwrapOptions(payload);
                switch action
                    case 'load'
                        obj.UnwrapSnapshot=[];
                        data.points=exportPoints(series,40000);
                    case 'detect'
                        obj.UnwrapSnapshot=[];
                        halfWavelength=phase_stamps.exportHalfWavelength(obj.WorkDir,source);
                        detection=phase_stamps.detectUnwrapJumps(series,halfWavelength,options);
                        snapshot=phase_stamps.unwrapSnapshot(series,detection);
                        snapshot.token=char(java.util.UUID.randomUUID());
                        snapshot.source=source;snapshot.workDir=obj.WorkDir;
                        obj.UnwrapSnapshot=snapshot;data.detectionToken=snapshot.token;
                        data.points=exportPoints(series,40000);
                        data.groups=unwrapGroupsForPage(detection,series);
                        data.halfWavelengthMm=halfWavelength;
                        data.timeOrigin=timeOrigin(obj.WorkDir,source);
                        data.message=sprintf(['%d group(s) found; %d isolated candidate jump(s) ' ...
                            'and %d PS too noisy to check were left out.'], ...
                            numel(detection.groups),detection.isolatedCount,detection.noisyCount);
                    case 'create'
                        snapshot=obj.UnwrapSnapshot;
                        if isempty(snapshot)||~isfield(payload,'detectionToken')|| ...
                                ~strcmp(snapshot.token,char(string(payload.detectionToken)))|| ...
                                ~strcmp(snapshot.source,source)||~strcmp(snapshot.workDir,obj.WorkDir)
                            error('PHASE:UnwrapStaleDetection','Check the export again before selecting corrections.');
                        end
                        groups=double(payload.groups(:)');
                        result=phase_stamps.createUnwrapCorrectedExport(obj.WorkDir,source,groups,options,snapshot);
                        obj.UnwrapSnapshot=[];
                        data.created=rmfield(result,{'detection','applied'});
                        data.message=sprintf('Created %s with %d correction(s) (the source export is unchanged).', ...
                            result.name,numel(result.applied));
                        obj.logCreatedExport(result);
                end
            catch ME
                data.ok=false;
                data.message=ME.message;
                obj.appendLog(['Unwrapping check: ' ME.message]);
            end
            obj.finishExportTool();
            sendEventToHTMLSource(obj.HTML,'UnwrapData',data);
            obj.sendState();
        end

        function ok=beginExportTool(obj,eventName,data)
            %BEGINEXPORTTOOL Mark an export tool busy, or tell the page to wait.
            ok=~(obj.IsRunning||obj.ExportToolBusy);
            if ok
                obj.ExportToolBusy=true;
            else
                % The page waits for an answer before enabling its buttons.
                data.ok=false;
                data.message='Wait for the current operation to finish.';
                sendEventToHTMLSource(obj.HTML,eventName,data);
            end
        end

        function finishExportTool(obj)
            %FINISHEXPORTTOOL Clear the busy flag of the export tools.
            if isvalid(obj),obj.ExportToolBusy=false;end
        end

        function [series,source]=exportSeries(obj,payload,reload)
            %EXPORTSERIES Export named by PAYLOAD.source (default: the run's export).
            %   Only exports listed by phase_stamps.listSeriesExports are
            %   accepted. The last export read is cached until its file changes.
            available=phase_stamps.listSeriesExports(obj.WorkDir, ...
                char(string(obj.SavedConfig.export_name)));
            if isempty(available)
                error('PHASE_StaMPS:noSeriesExport', ...
                    'No displacement export yet: complete an unwrapped PSI run first.');
            end
            source=available{1};
            if isstruct(payload)&&isfield(payload,'source')&&strlength(string(payload.source))>0
                source=char(string(payload.source));
                if ~any(strcmp(available,source))
                    error('PHASE_StaMPS:unknownExport','Unknown export %s.',source);
                end
            end
            pathValue=phase_stamps.seriesExportPath(fullfile(obj.WorkDir,'EXPORT'),source);
            listing=dir(pathValue);
            if reload||isempty(obj.SeriesCache)|| ...
                    ~strcmp(obj.SeriesCache.path,pathValue)|| ...
                    obj.SeriesCache.datenum~=listing.datenum
                obj.SeriesCache=struct('path',pathValue,'datenum',listing.datenum, ...
                    'series',phase_project.readSeriesExport(pathValue));
            end
            series=obj.SeriesCache.series;
        end

        function logCreatedExport(obj,result)
            %LOGCREATEDEXPORT Report a derived export in the run log.
            obj.appendLog(['Export written: ' result.csv]);
            if ~isempty(result.published)
                obj.appendLog(['Published to ' result.published]);
            end
        end

        function cachePsiTiles(obj,payload)
            %CACHEPSITILES Download satellite map tiles requested by the page.
            if obj.MapTileBusy || ~isstruct(payload) || ~isfield(payload,'requests'),return;end
            obj.MapTileBusy=true;
            try
                result=phase_stamps.cachePsiMapTiles(obj.InstallRoot,obj.UiDir,payload.requests);
                sendEventToHTMLSource(obj.HTML,'MapTilesReady',result);
            catch ME
                obj.appendLog(['Satellite background unavailable: ' ME.message]);
                sendEventToHTMLSource(obj.HTML,'MapTilesReady',struct('keys',{{}},'failedCount',1));
            end
            obj.MapTileBusy=false;
        end

        %% Atmospheric correction
        function atmosphereOperation(obj,action,payload)
            %ATMOSPHEREOPERATION Load, compute or export the atmospheric assessment.
            %   ACTION is atmosphereload, atmospherecompare or atmosphereexport.
            %   Before a TRAIN run has produced files/atmosphere/current.mat the
            %   page only gets the PS map, to draw the estimation/evaluation
            %   areas. Afterwards the report of compareAtmosphere is cached for
            %   this folder; "compare" recomputes it (re-running StaMPS from
            %   step 6 without correction in a temporary copy of the step-5
            %   checkpoint, see compareAtmosphere). PAYLOAD.layer, .epoch and
            %   .point select what atmosphereView returns. Answers with
            %   AtmosphereData.
            %
            %   See also phase_stamps.compareAtmosphere,
            %   phase_stamps.atmosphereView, phase_stamps.exportAtmosphere.
            if obj.IsRunning || obj.AtmosphereBusy, return; end
            obj.AtmosphereBusy = true;
            try
                obj.updateFromPayload(payload);
                current = fullfile(obj.WorkDir,'files','atmosphere','current.mat');
                if ~isfile(current)
                    % No TRAIN run yet: show the PS so the areas can be drawn.
                    data = phase_stamps.psiAreaMap(obj.Config);
                    data.ok = true;
                    data.available = false;
                    data.message = ['Draw optional stable estimation and independent evaluation ' ...
                        'areas. Results become available after an unwrapped TRAIN run.'];
                else
                    compare = strcmp(action,'atmospherecompare');
                    if compare
                        % The comparison runs StaMPS: same runtime and live
                        % log as a normal processing run.
                        phase_stamps.prepareRuntime(obj.Config);
                        phase_stamps.repairStaMPSCompatibility(obj.Config.installation_folder);
                        obj.configureLiveLog();
                        obj.beginLiveDiary();
                        diaryCleanup = onCleanup(@()obj.endLiveDiary()); %#ok<NASGU>
                        obj.sendState();
                        drawnow;
                    end
                    if compare || isempty(obj.AtmosphereCache)
                        obj.AtmosphereCache = phase_stamps.compareAtmosphere(obj.WorkDir,compare);
                    end
                    report = obj.AtmosphereCache;

                    % View selection sent by the page (defaults: first epoch,
                    % first PS, layer before correction).
                    layer = 'before';
                    epoch = 1;
                    point = 1;
                    if isfield(payload,'layer'), layer = char(string(payload.layer)); end
                    if isfield(payload,'epoch'), epoch = payload.epoch; end
                    if isfield(payload,'point'), point = payload.point; end
                    data = phase_stamps.atmosphereView(report,layer,epoch,point);
                    data.available = true;

                    if strcmp(action,'atmosphereexport')
                        path = phase_stamps.exportAtmosphere(obj.WorkDir,report);
                        data.message = ['Saved comparison and metrics to ' path ...
                            '; figures are in EXPORT/figures.'];
                    end
                end
                sendEventToHTMLSource(obj.HTML,'AtmosphereData',data);
            catch ME
                obj.appendLog(['Atmospheric assessment: ' ME.message]);
                sendEventToHTMLSource(obj.HTML,'AtmosphereData',struct('ok',false,'message',ME.message));
            end
            obj.AtmosphereBusy = false;
            obj.sendState();
        end

        function cdsOperation(obj,payload)
            %CDSOPERATION Save, test or report the Copernicus CDS API key.
            %   PAYLOAD.action is status, save or test; PAYLOAD.token is the
            %   API key typed by the user (save only). The key goes to Python
            %   through stdin and is never logged. Progress of the package
            %   installation and of the CDS check goes to the page as
            %   CdsSetupProgress; the answer is CdsSetupData.
            %
            %   See also phase_stamps.cdsSetup.
            action = char(string(payload.action));
            token = '';
            if isfield(payload,'token'), token = payload.token; end
            progress = @(stage,state,detail) obj.sendCdsProgress(stage,state,detail);
            try
                result = phase_stamps.cdsSetup(action,token,progress);
            catch ME
                % Errors raised here never contain the key. A failed
                % package installation goes to the log in full (pip output);
                % anything else gets a generic hint.
                if strcmp(ME.identifier,'PHASE:ERA5Dependencies')
                    obj.appendLog(ME.message);
                    message = ['The ERA5 Python packages could not be installed. ' ...
                        'Check your internet connection; the pip output is in Run monitor.'];
                    stage = 'packages';
                else
                    message = 'The setup could not be completed. Check Python and the permissions of your user profile.';
                    stage = 'verify';
                end
                result = struct('ok',false,'stage',stage,'message',message);
            end
            clear token payload
            sendEventToHTMLSource(obj.HTML,'CdsSetupData',result);
        end

        function sendCdsProgress(obj,stage,state,detail)
            %SENDCDSPROGRESS Tell the page how the ERA5 setup is going.
            try
                sendEventToHTMLSource(obj.HTML,'CdsSetupProgress', ...
                    struct('stage',stage,'state',state,'detail',char(string(detail))));
                drawnow limitrate
            catch
            end
        end

        function openCdsPage(~,payload)
            %OPENCDSPAGE Open the CDS profile or the ERA5 licence page in the browser.
            pages = struct( ...
                'profile','https://cds.climate.copernicus.eu/profile', ...
                'licence','https://cds.climate.copernicus.eu/datasets/reanalysis-era5-pressure-levels?tab=download');
            page = char(string(payload.page));
            if isfield(pages,page)
                web(pages.(page),'-browser');
            end
        end

        function replyBusy(obj,name)
            %REPLYBUSY Tell the page that an atmospheric comparison is running.
            %   Only events whose page waits for an answer get one; the others
            %   (state changes, field edits) are simply dropped, as the buttons
            %   are disabled while state.atmosphereBusy is true.
            message = 'An atmospheric comparison is running: wait for it to finish.';
            switch lower(name)
                case {'atmosphereload','atmospherecompare','atmosphereexport'}
                    sendEventToHTMLSource(obj.HTML,'AtmosphereData',struct('ok',false,'message',message));
                case 'cdssetup'
                    sendEventToHTMLSource(obj.HTML,'CdsSetupData',struct('ok',false,'message',message));
                otherwise
                    obj.appendLog(message);
            end
        end

        %% Interface state and logs
        function sendState(obj)
            %SENDSTATE Send the complete state to the page.
            if isempty(obj.HTML) || ~isvalid(obj.HTML), return; end
            state = struct();
            state.kind = 'state';
            state.atmosphereBusy = obj.AtmosphereBusy;
            state.version = phase_project.displayVersion(obj.InstallRoot);
            state.workDir = obj.WorkDir;
            state.configPath = fullfile(obj.WorkDir, 'input_StaMPS.mat');
            state.schema = phase_stamps.schema();
            state.config = phase_stamps.configToUi(obj.Config);
            state.detectedFields = obj.AutoDetectedFields;
            state.dirty = obj.IsDirty;
            state.running = obj.IsRunning;
            state.status = obj.Status;
            state.statusDetail = obj.StatusDetail;
            state.logs = obj.Logs;
            state.liveLogUrl = obj.LiveLogUrl;
            patches = dir(fullfile(obj.WorkDir,'PATCH_*'));
            state.patchCount = nnz([patches.isdir]);
            state.pickerAvailable = ~isempty( ...
                phase_stamps.tsValueType(obj.WorkDir,obj.Config));
            % Displacement exports for the export tools: the run's, then
            % those derived from it (reference area, unwrapping check).
            try
                state.seriesExports = phase_stamps.listSeriesExports(obj.WorkDir, ...
                    char(string(obj.SavedConfig.export_name)));
            catch
                state.seriesExports = {}; % No saved configuration yet.
            end
            obj.HTML.Data = state;
            drawnow limitrate
        end

        function configureLiveLog(obj)
            %CONFIGURELIVELOG Choose the diary file for this session.
            runtimeDir = fullfile(obj.UiDir,'runtime_logs');
            if ~isfolder(runtimeDir), mkdir(runtimeDir); end
            token = char(java.util.UUID.randomUUID());
            fileName = ['stamps_' token '.log'];
            obj.LiveLogFile = fullfile(runtimeDir,fileName);
            obj.LiveLogUrl = ['runtime_logs/' fileName];
        end

        function beginLiveDiary(obj)
            %BEGINLIVEDIARY Start recording the command window to the live log.
            obj.endLiveDiary();
            if isempty(obj.LiveLogFile), obj.configureLiveLog(); end
            try
                if isfile(obj.LiveLogFile), delete(obj.LiveLogFile); end
                diary(obj.LiveLogFile);
                diary on
                obj.DiaryActive = true;
            catch ME
                obj.DiaryActive = false;
                obj.appendLog(['Live Command Window capture unavailable: ' ME.message]);
            end
        end

        function endLiveDiary(obj)
            %ENDLIVEDIARY Stop recording and copy the log into the project.
            if ~obj.DiaryActive, return; end
            try, diary off; catch, end
            obj.DiaryActive = false;
            projectRoot = phase_project.findRoot(obj.WorkDir);
            if ~isempty(projectRoot) && isfile(obj.LiveLogFile)
                try
                    projectPaths = phase_project.paths(projectRoot);
                    [~,name,extension] = fileparts(obj.LiveLogFile);
                    copyfile(obj.LiveLogFile, ...
                        fullfile(projectPaths.logs,[name extension]),'f');
                catch ME
                    obj.appendLog(['Could not save project log: ' ME.message]);
                end
            end
        end

        function showError(obj, titleText, message)
            %SHOWERROR Show an error dialog, or a warning if no figure is available.
            try
                uialert(obj.UIFigure, char(string(message)), titleText);
            catch
                warning('%s: %s', titleText, char(string(message)));
            end
        end

        %% TS Points page
        function tsPickerOperation(obj,payload)
            %TSPICKEROPERATION Load, snap, import, save or export TS points.
            %   PAYLOAD.action is
            %     load   - PS positions and rates, and aoi_points.csv if present
            %     snap   - PS nearest to PAYLOAD.lon/lat
            %     series - series that the export writes for PAYLOAD.points
            %     import - point list from a CSV chosen by the user
            %     save   - PAYLOAD.points to a CSV chosen by the user
            %     export - time series of the PS within each point's radius
            %   Answers with TsPickerData.
            action='load';
            if isstruct(payload)&&isfield(payload,'action'),action=lower(char(string(payload.action)));end
            data=struct('action',action,'ok',true,'message','');
            if ~obj.beginExportTool('TsPickerData',data),return;end
            cleanup=onCleanup(@()obj.finishExportTool()); %#ok<NASGU>
            try
                series=obj.tsPickerSeries(strcmp(action,'load'));
                defaultRadius=payloadNumber(payload,'defaultRadius',100);
                switch action
                    case 'load'
                        data.points=exportPoints(struct('lon',series.lonlat(:,1), ...
                            'lat',series.lonlat(:,2),'velocity',series.rate),40000);
                        data.pointCount=size(series.lonlat,1);
                        data.rateLimit=max(1,prctile(abs(series.rate(isfinite(series.rate))),98));
                        data.valueType=series.valueType;
                        data.firstDate=char(datetime(series.day(1),'ConvertFrom','datenum','Format','yyyy-MM-dd'));
                        data.lastDate=char(datetime(series.day(end),'ConvertFrom','datenum','Format','yyyy-MM-dd'));
                        data.dateCount=numel(series.day);
                        data.list=struct('id',{},'lon',{},'lat',{},'radiusM',{});
                        autoload=fullfile(obj.WorkDir,'aoi_points.csv');
                        data.message=sprintf('%d PS loaded (%s).',data.pointCount,series.valueType);
                        if isfile(autoload)
                            try
                                data.list=pointListForPage(phase_stamps.readTsPointList(autoload,defaultRadius));
                                data.message=[data.message ' Previous point list loaded.'];
                            catch ME
                                data.message=[data.message ' Point list not loaded: ' ME.message];
                            end
                        end
                    case 'snap'
                        lon=payloadNumber(payload,'lon',NaN);lat=payloadNumber(payload,'lat',NaN);
                        dx=(series.lonlat(:,1)-lon).*111320.*cosd(lat);
                        dy=(series.lonlat(:,2)-lat).*111320;
                        [~,nearest]=min(dx.^2+dy.^2);
                        data.point=struct('index',nearest,'lon',series.lonlat(nearest,1), ...
                            'lat',series.lonlat(nearest,2),'rate',series.rate(nearest), ...
                            'distanceM',sqrt(dx(nearest)^2+dy(nearest)^2));
                    case 'series'
                        data.days=series.day(:)'-series.day(1);
                        data.firstDate=char(datetime(series.day(1),'ConvertFrom','datenum','Format','yyyy-MM-dd'));
                        data.series=struct('id',{},'count',{},'values',{},'low',{},'high',{},'rate',{});
                        if isfield(payload,'points')&&~isempty(payload.points)
                            data.series=phase_stamps.tsPointSeries(series,pointListFromPage(payload));
                        end
                        data.revision=payloadNumber(payload,'revision',0);
                    case 'import'
                        [file,folder]=uigetfile({'*.csv','CSV files'},'Load point list',obj.WorkDir);
                        if isequal(file,0)
                            data.cancelled=true;
                        else
                            data.list=pointListForPage(phase_stamps.readTsPointList( ...
                                fullfile(folder,file),defaultRadius));
                            data.message=sprintf('Loaded %d points.',numel(data.list));
                        end
                    case 'save'
                        points=pointListFromPage(payload);
                        [file,folder]=uiputfile({'*.csv','CSV files'},'Save point list', ...
                            fullfile(obj.WorkDir,'aoi_points.csv'));
                        if isequal(file,0)
                            data.cancelled=true;
                        else
                            writetable(points,fullfile(folder,file));
                            data.message='Point list saved.';
                        end
                    case 'export'
                        points=pointListFromPage(payload);
                        temporaryCsv=[tempname '.csv'];
                        removeCsv=onCleanup(@()deleteIfPresent(temporaryCsv)); %#ok<NASGU>
                        writetable(points,temporaryCsv);
                        ts_export_batch(series.matPath,temporaryCsv, ...
                            fullfile(obj.WorkDir,'EXPORT'),defaultRadius,series.exportName);
                        published=phase_stamps.publishExports(obj.WorkDir);
                        if isempty(published)
                            data.message=sprintf('%d time series exported to EXPORT.',height(points));
                        else
                            data.message=sprintf('%d time series exported to project results.',height(points));
                        end
                        obj.appendLog(['TS Points: ' data.message]);
                    otherwise
                        error('PHASE_StaMPS:pickerAction','Unknown TS Points action %s.',action);
                end
            catch ME
                data.ok=false;
                data.message=ME.message;
                obj.appendLog(['TS Points: ' ME.message]);
            end
            obj.finishExportTool();
            sendEventToHTMLSource(obj.HTML,'TsPickerData',data);
        end

        function series=tsPickerSeries(obj,reload)
            %TSPICKERSERIES Series of the TS Points page, cached until its file changes.
            if ~reload&&~isempty(obj.TsPickerCache)&&strcmp(obj.TsPickerCache.workDir,obj.WorkDir)
                listing=dir(obj.TsPickerCache.data.matPath);
                if ~isempty(listing)&&listing.datenum==obj.TsPickerCache.datenum
                    series=obj.TsPickerCache.data;
                    return
                end
            end
            series=phase_stamps.tsPickerSeries(obj.WorkDir,obj.Config);
            listing=dir(series.matPath);
            obj.TsPickerCache=struct('workDir',obj.WorkDir,'datenum',listing.datenum,'data',series);
        end
    end
end

%% Local helpers
function points = exportPoints(series,maxPoints)
%EXPORTPOINTS [lon lat velocity index] rows for the maps, evenly thinned.
%   INDEX is the row of the PS in the export, used to colour group members.
valid=find(isfinite(series.lon)&isfinite(series.lat)&isfinite(series.velocity));
if numel(valid)>maxPoints
    valid=valid(round(linspace(1,numel(valid),maxPoints)));
end
points=[series.lon(valid) series.lat(valid) series.velocity(valid) valid];
end

function area = referenceArea(payload)
%REFERENCEAREA Circular reference area from a page payload.
area=struct('type','circle', ...
    'centerLonLat',[payloadNumber(payload,'lon',NaN) payloadNumber(payload,'lat',NaN)], ...
    'radiusM',payloadNumber(payload,'radiusM',NaN));
end

function options = referenceOptions(payload)
%REFERENCEOPTIONS Options of phase_stamps.rereference from a page payload.
options=struct('excludeOutliers',isfield(payload,'excludeOutliers')&&logical(payload.excludeOutliers));
end

function summary = referenceSummary(series,info)
%REFERENCESUMMARY Values shown in the page for a reference area.
summary=struct('pointCount',info.pointCount,'excludedCount',info.excludedCount, ...
    'velocityShift',info.velocityShift,'velocityDispersion',info.velocityDispersion, ...
    'seriesVelocity',info.seriesVelocity,'annualAmplitude',info.annualAmplitude, ...
    'timeDays',series.timeDays(:)','referenceSeries',info.referenceSeries(:)', ...
    'referenceStdOfMean',info.referenceStdOfMean(:)','warnings',{info.warnings});
end

function options = unwrapOptions(payload)
%UNWRAPOPTIONS Options of phase_stamps.detectUnwrapJumps from a page payload.
options=struct('clusterRadiusM',payloadNumber(payload,'clusterRadiusM',200), ...
    'minClusterPoints',payloadNumber(payload,'minClusterPoints',5));
end

function groups = unwrapGroupsForPage(detection,series)
%UNWRAPGROUPSFORPAGE Groups of a detection with the coordinates of their PS.
groups=detection.groups;
for k=1:numel(groups)
    members=groups(k).pointIndices;
    groups(k).points=[series.lon(members) series.lat(members)];
end
if ~isempty(groups),groups=rmfield(groups,'pointIndices');end
end

function origin = timeOrigin(workDir,exportName)
%TIMEORIGIN Date of day 0 of an export (yyyy-MM-dd), or '' if unknown.
metadata=phase_stamps.seriesMetadata(fullfile(workDir,'EXPORT'),exportName);
origin='';
if isfield(metadata,'timeOrigin'),origin=char(string(metadata.timeOrigin));end
end

function value = payloadNumber(payload,name,default)
%PAYLOADNUMBER Numeric field of a page payload, or DEFAULT.
value=default;
if isstruct(payload)&&isfield(payload,name)
    candidate=double(string(payload.(name)));
    if isscalar(candidate)&&isfinite(candidate),value=candidate;end
end
end

function pos = centeredPosition(width, height)
%CENTEREDPOSITION Figure position of WIDTHxHEIGHT centred on the screen.
screen = get(groot, 'ScreenSize');
width = min(width, max(1000, screen(3) - 80));
height = min(height, max(700, screen(4) - 120));
pos = [max(20, (screen(3)-width)/2), max(40, (screen(4)-height)/2), width, height];
end

function out = ternary(condition, yesValue, noValue)
%TERNARY Return YESVALUE if CONDITION is true, otherwise NOVALUE.
if condition, out = yesValue; else, out = noValue; end
end

function openFolder(pathValue)
%OPENFOLDER Open a folder in the system file browser.
if ispc
    winopen(pathValue);
else
    desktop = java.awt.Desktop.getDesktop();
    desktop.open(java.io.File(pathValue));
end
end

function openFile(pathValue)
%OPENFILE Open a file with the default application.
if ispc
    winopen(pathValue);
else
    desktop = java.awt.Desktop.getDesktop();
    desktop.open(java.io.File(pathValue));
end
end

function list = pointListForPage(points)
%POINTLISTFORPAGE Point table as the structs the TS Points page shows.
list = struct('id',cellstr(points.id),'lon',num2cell(points.lon), ...
    'lat',num2cell(points.lat),'radiusM',num2cell(points.radius_m));
list = list(:)';
end

function points = pointListFromPage(payload)
%POINTLISTFROMPAGE Points sent by the TS Points page as a table.
%   Errors when the list is empty or a coordinate or radius is invalid.
rows = [];
if isstruct(payload) && isfield(payload,'points'), rows = payload.points; end
if iscell(rows), rows = [rows{:}]; end
if isempty(rows)
    error('PHASE_StaMPS:pickerEmpty','Select at least one point first.');
end
id = string({rows.id})';
lon = double([rows.lon])'; lat = double([rows.lat])'; radius = double([rows.radiusM])';
if any(~isfinite(lon) | abs(lon)>180 | ~isfinite(lat) | abs(lat)>90 | ...
        ~isfinite(radius) | radius<=0) || any(strlength(id)==0)
    error('PHASE_StaMPS:pickerPoints', ...
        'Every point needs an ID, a valid longitude and latitude, and a positive radius.');
end
points = table(id,lon,lat,radius,'VariableNames',{'id','lon','lat','radius_m'});
end

function deleteIfPresent(pathValue)
%DELETEIFPRESENT Delete a file if it exists.
if isfile(pathValue), delete(pathValue); end
end
