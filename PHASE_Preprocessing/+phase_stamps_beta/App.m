classdef App < handle
    %APP Controller of the StaMPS PSI user interface.
    %   APP = phase_stamps_beta.App(WORKDIR, LAUNCHERDIR) opens the StaMPS
    %   module in its own window for the dataset folder WORKDIR (an
    %   ASC_*/DES_* folder created by Preprocessing). LAUNCHERDIR is the
    %   folder holding the interface files (phase_stamps_beta_ui).
    %   APP = phase_stamps_beta.App(WORKDIR, LAUNCHERDIR, PARENT) embeds the
    %   interface in the container PARENT (used by the PHASE hub).
    %
    %   The interface is an HTML page shown in a uihtml component. The page
    %   sends events handled by onHtmlEvent; this class answers by pushing
    %   the full state with sendState. The processing itself is done by
    %   phase_stamps_beta.runProcessing through a ProcessingContext.
    %   Besides the configuration and the run, the app manages the map of
    %   the PSI area, the radar-grid diagnostic map and the time-series
    %   picker, shown in a MATLAB panel over the page.
    %
    %   The configuration is stored as input_StaMPS.mat in the dataset
    %   folder. Values detected from the data are shown as unsaved changes;
    %   Start saves them automatically.
    %
    %   See also phase_stamps_beta.runProcessing,
    %   phase_stamps_beta.ProcessingContext, phase_hub.App.

    properties (SetAccess = private)
        % --- User interface ---------------------------------------------
        UIFigure                % Figure hosting the interface
        HTML                    % uihtml component with the page
        HostContainer           % Container the interface is placed in
        ContentGrid             % 1x1 grid holding HTML inside the container
        OwnsFigure = true       % False when embedded in the hub

        % --- Folders and configuration -----------------------------------
        WorkDir                 % StaMPS dataset folder
        LauncherDir             % Folder holding the interface files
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

        % --- Time-series picker ------------------------------------------
        TSPickerOverlay = []    % Panel shown over the page
        TSPickerContainer = []  % Panel the picker is drawn in
        TSPickerCleanup = []    % Function closing the picker

        % --- Maps ----------------------------------------------------------
        MapTileBusy = false     % A satellite-tile download is in progress
        GridMapSource = []      % Cached radar-grid diagnostics
        GridMapBusy = false     % A radar-grid map operation is running
    end

    methods
        function obj = App(workDir, launcherDir, parent)
            %APP Load and auto-complete the configuration, then build the interface.
            obj.WorkDir = char(java.io.File(workDir).getCanonicalPath());
            obj.LauncherDir = launcherDir;
            obj.UiDir = phase_project.uiRuntime( ...
                fullfile(launcherDir,'phase_stamps_beta_ui'),'stamps');

            [loaded, info] = phase_stamps_beta.loadConfig(obj.WorkDir);
            obj.SavedConfig = loaded;
            [detected, fields, messages] = ...
                phase_stamps_beta.autoDetectConfig(loaded, obj.WorkDir);
            obj.Config = detected;
            obj.AutoDetectedFields = fields;
            obj.IsDirty = ~phase_stamps_beta.configsEqual( ...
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
            obj.createTsPickerOverlay();
            if obj.OwnsFigure
                obj.UIFigure.AutoResizeChildren = 'off';
                obj.UIFigure.SizeChangedFcn = @(~,~) obj.layoutTsPickerOverlay();
            end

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
            fprintf('[PHASE beta %s] %s\n', timestamp, message);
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
            %OPENTSPICKER Show the time-series picker over the page.
            %   Also called by the processing context during a run.
            try
                obj.closeTsPicker();
                if isempty(obj.TSPickerOverlay) || ~isvalid(obj.TSPickerOverlay)
                    obj.createTsPickerOverlay();
                end
                obj.layoutTsPickerOverlay();
                obj.TSPickerOverlay.Visible = 'on';
                try, uistack(obj.TSPickerOverlay,'top'); catch, end
                drawnow;
                obj.TSPickerCleanup = phase_stamps_beta.openTsPicker( ...
                    obj.WorkDir, obj.Config, obj.TSPickerContainer);
                obj.appendLog('TS Points picker loaded inside PHASE StaMPS.');
            catch ME
                try, obj.TSPickerOverlay.Visible = 'off'; catch, end
                obj.showError('TS picker unavailable', ME.message);
                obj.appendLog(['TS picker failed: ' ME.message]);
            end
        end

        function delete(obj)
            %DELETE Close the picker, stop the diary and remove the interface.
            obj.closeTsPicker();
            obj.endLiveDiary();
            try
                if obj.OwnsFigure && ~isempty(obj.UIFigure) && isvalid(obj.UIFigure)
                    obj.UIFigure.CloseRequestFcn = [];
                    obj.UIFigure.SizeChangedFcn = [];
                    obj.UIFigure.UserData = [];
                    delete(obj.UIFigure);
                elseif ~obj.OwnsFigure
                    if ~isempty(obj.TSPickerOverlay) && isvalid(obj.TSPickerOverlay)
                        delete(obj.TSPickerOverlay);
                    end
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

            try
                switch lower(name)
                    case 'ready'
                        obj.sendState();
                    case 'refreshpsimap'
                        if obj.IsRunning,return;end
                        obj.updateFromPayload(payload);
                        obj.refreshPsiMap();
                    case 'maptilesrequested'
                        obj.cachePsiTiles(payload);
                    case 'refreshgridmap'
                        obj.updateGridMap(payload);
                    case 'exportgridmap'
                        obj.exportGridMap(payload);
                    case 'opengridexports'
                        openFolder(fullfile(obj.WorkDir,'EXPORT'));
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
                    case 'opentspicker'
                        obj.updateFromPayload(payload);
                        obj.openTsPicker();
                    case 'closetspicker'
                        obj.closeTsPicker();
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
            [loaded, info] = phase_stamps_beta.loadConfig(obj.WorkDir);
            [detected, fields, messages] = ...
                phase_stamps_beta.autoDetectConfig(loaded, obj.WorkDir);
            obj.SavedConfig = loaded;
            obj.Config = detected;
            obj.AutoDetectedFields = fields;
            obj.IsDirty = ~phase_stamps_beta.configsEqual(loaded, detected) || ...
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
            [errors, warnings] = phase_stamps_beta.validateConfig(candidate, false);
            if ~isempty(errors)
                error('PHASE_StaMPS_beta:invalidConfiguration', '%s', strjoin(errors, newline));
            end
            candidate = obj.routePsiDataset(candidate);
            phase_stamps_beta.saveConfig(obj.WorkDir, candidate);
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
                error('PHASE_StaMPS_beta:missingBrowseField', 'Browse action has no target field.');
            end
            fieldName = char(string(payload.field));
            if ~any(strcmp(fieldName, {'installation_folder','project_path'}))
                error('PHASE_StaMPS_beta:invalidBrowseField', 'Unsupported path field: %s', fieldName);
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
                ~phase_stamps_beta.configsEqual(obj.Config, obj.SavedConfig);
        end

        function cfg = configFromPayload(obj, payload)
            %CONFIGFROMPAYLOAD Configuration contained in an event payload.
            if ~isstruct(payload) || ~isfield(payload, 'config')
                error('PHASE_StaMPS_beta:missingConfig', 'The interface did not send a configuration.');
            end
            cfg = phase_stamps_beta.uiToConfig(payload.config, obj.Config);
        end

        function candidate = routePsiDataset(obj,candidate)
            %ROUTEPSIDATASET Switch to the dataset folder of the selected PSI area.
            %   A PSI area smaller than the full dataset is processed in its own
            %   folder (see psiAreaWorkDir); the hub is told about the new folder.
            [target,candidate] = phase_stamps_beta.psiAreaWorkDir(obj.WorkDir,candidate);
            target=char(java.io.File(target).getCanonicalPath());
            if strcmp(target,obj.WorkDir),return;end
            obj.closeTsPicker();
            if ~isfolder(target),mkdir(target);end
            obj.WorkDir=target;
            obj.GridMapSource=[];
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
            candidate = obj.configFromPayload(payload);
            [errors, warnings] = phase_stamps_beta.validateConfig(candidate, true);
            if ~isempty(errors)
                error('PHASE_StaMPS_beta:invalidConfiguration', '%s', strjoin(errors, newline));
            end
            candidate = obj.routePsiDataset(candidate);
            savedBeforeRun = obj.IsDirty || ~isfile(fullfile(obj.WorkDir,'input_StaMPS.mat')) || ...
                isempty(obj.SavedConfig) || ...
                ~phase_stamps_beta.configsEqual(candidate, obj.SavedConfig);
            if savedBeforeRun
                phase_stamps_beta.saveConfig(obj.WorkDir, candidate);
                obj.SavedConfig = candidate;
                obj.IsDirty = false;
            end

            runtimeMessages = phase_stamps_beta.prepareRuntime(candidate);
            compatibility = phase_stamps_beta.repairStaMPSCompatibility( ...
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

            adapter = phase_stamps_beta.ProcessingContext(obj, candidate);
            obj.GridMapSource=[];
            try
                result = phase_stamps_beta.runProcessing(adapter);
            catch ME
                result = struct('ok', false, 'message', ME.message, ...
                    'identifier', ME.identifier);
                obj.appendLog(['Processing engine failed before its internal error handler [' ...
                    ME.identifier ']: ' ME.message]);
            end
            if result.ok
                try
                    published = phase_stamps_beta.publishExports(obj.WorkDir);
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
                data=phase_stamps_beta.psiAreaMap(obj.Config);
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
                    obj.GridMapSource=phase_stamps_beta.exportGridDiagnostics( ...
                        obj.WorkDir,obj.SavedConfig,@(m)obj.appendLog(m),struct('interactiveOnly',true));
                end
                data=phase_stamps_beta.radarGridMap(obj.GridMapSource,payload);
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
                    obj.GridMapSource=phase_stamps_beta.exportGridDiagnostics( ...
                        obj.WorkDir,obj.SavedConfig,[],struct('interactiveOnly',true));
                end
                view=phase_stamps_beta.radarGridMap(obj.GridMapSource,payload);
                phase_stamps_beta.exportGridDiagnostics(obj.WorkDir,obj.SavedConfig, ...
                    @(m)obj.appendLog(m),struct('bounds',view.bounds));
                phase_stamps_beta.publishExports(obj.WorkDir);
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

        function cachePsiTiles(obj,payload)
            %CACHEPSITILES Download satellite map tiles requested by the page.
            if obj.MapTileBusy || ~isstruct(payload) || ~isfield(payload,'requests'),return;end
            obj.MapTileBusy=true;
            try
                result=phase_stamps_beta.cachePsiMapTiles(obj.LauncherDir,obj.UiDir,payload.requests);
                sendEventToHTMLSource(obj.HTML,'MapTilesReady',result);
            catch ME
                obj.appendLog(['Satellite background unavailable: ' ME.message]);
                sendEventToHTMLSource(obj.HTML,'MapTilesReady',struct('keys',{{}},'failedCount',1));
            end
            obj.MapTileBusy=false;
        end

        %% Interface state and logs
        function sendState(obj)
            %SENDSTATE Send the complete state to the page.
            if isempty(obj.HTML) || ~isvalid(obj.HTML), return; end
            state = struct();
            state.kind = 'state';
            state.version = phase_project.displayVersion(fileparts(obj.LauncherDir));
            state.workDir = obj.WorkDir;
            state.configPath = fullfile(obj.WorkDir, 'input_StaMPS.mat');
            state.schema = phase_stamps_beta.schema();
            state.config = phase_stamps_beta.configToUi(obj.Config);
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
                phase_stamps_beta.tsValueType(obj.WorkDir,obj.Config));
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

        %% Time-series picker
        function createTsPickerOverlay(obj)
            %CREATETSPICKEROVERLAY Create the hidden panel that hosts the picker.
            if ~isempty(obj.TSPickerOverlay) && isvalid(obj.TSPickerOverlay)
                return
            end
            obj.TSPickerOverlay = uipanel(obj.HostContainer, ...
                'BorderType','none','BackgroundColor',[0.965 0.978 0.997], ...
                'Visible','off');
            outer = uigridlayout(obj.TSPickerOverlay,[1 1]);
            outer.Padding = [0 0 0 0];
            obj.TSPickerContainer = uipanel(outer, ...
                'BorderType','none','BackgroundColor',[0.965 0.978 0.997]);
            obj.layoutTsPickerOverlay();
        end

        function layoutTsPickerOverlay(obj)
            %LAYOUTTSPICKEROVERLAY Place the picker panel beside the page sidebar.
            if isempty(obj.TSPickerOverlay) || ~isvalid(obj.TSPickerOverlay) || ...
                    isempty(obj.UIFigure) || ~isvalid(obj.UIFigure)
                return
            end
            position = obj.HostContainer.Position;
            sidebarWidth = 254;
            if position(3) <= 1150, sidebarWidth = 224; end
            topbarHeight = 72;
            obj.TSPickerOverlay.Units = 'pixels';
            obj.TSPickerOverlay.Position = [sidebarWidth 0 ...
                max(100,position(3)-sidebarWidth) ...
                max(100,position(4)-topbarHeight)];
        end

        function closeTsPicker(obj)
            %CLOSETSPICKER Close the picker and hide its panel.
            if ~isempty(obj.TSPickerCleanup)
                try, obj.TSPickerCleanup(); catch, end
                obj.TSPickerCleanup = [];
            end
            if ~isempty(obj.TSPickerOverlay) && isvalid(obj.TSPickerOverlay)
                obj.TSPickerOverlay.Visible = 'off';
            end
        end
    end
end

%% Local helpers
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
