classdef App < handle
    %APP Controller of the Preprocessing user interface.
    %   APP = phase_preprocessing.App(ROOTDIR) opens the Preprocessing
    %   module in its own window, using ROOTDIR (the PHASE installation) for
    %   both code and data.
    %   APP = phase_preprocessing.App(ROOTDIR, PROJECTDIR) works on the
    %   PHASE project PROJECTDIR.
    %   APP = phase_preprocessing.App(ROOTDIR, PROJECTDIR, PARENT) embeds
    %   the interface in the container PARENT (used by the PHASE hub).
    %
    %   The interface is an HTML page (ui/preprocessing) shown in
    %   a uihtml component. The page sends events handled by onHtmlEvent;
    %   this class answers by pushing the full state with sendState.
    %   Besides the configuration and the SNAP run itself (done by
    %   phase_preprocessing.ProcessingEngine), the app manages:
    %     - local Sentinel-1 / COSMO-SkyMed images (import, inventory);
    %     - Sentinel-1 search and download from ASF (Earthdata login),
    %       run as a background Python process polled by a timer;
    %     - the search for newer acquisitions to update an existing stack;
    %     - the AOI map, the preliminary PSI quality screening and the
    %       COSMO-SkyMed baseline preview.
    %
    %   The configuration is stored as input_preprocessing.mat in the
    %   project data folder and must be saved before a run can start.
    %
    %   See also phase_preprocessing.ProcessingEngine, phase_hub.App.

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

        % --- Engine, folders and configuration ---------------------------
        Engine                  % phase_preprocessing.ProcessingEngine
        RootDir                 % Installation folder (code)
        ProjectDir              % Project folder (data), or RootDir
        UiDir                   % Writable copy of the HTML interface
        Config                  % Configuration shown in the interface
        SavedConfig             % Configuration last saved to disk

        % --- Run state and logs ------------------------------------------
        Logs = {}               % Log entries (time, message)
        Status = 'idle'         % idle | saved | running | success | error
        StatusDetail = 'Initialising preprocessing engine' % Status text
        IsDirty = false         % Visible configuration differs from saved one
        IsRunning = false       % A run (or a long action) is in progress
        StopRequested = false   % The user force-stopped the run
        RunStartedAt = []       % Start time of the current run
        RunProgress = struct('percentage',0,'phase','Ready', ...
            'elapsedSeconds',0,'etaSeconds',-1,'etaHighSeconds',-1,'startedAt','', ...
            'indeterminate',false)

        % --- Map and local images ----------------------------------------
        MapBase                 % Coastline vectors for the map background
        MapFootprints           % Footprints of the local images
        MapPolygon              % AOI polygon (lon, lat), closed
        SlaveFiles              % Inventory of the images in 'slaves'
        MapTileBusy = false     % A satellite-tile download is in progress

        % --- ASF download and stack update ------------------------------
        Downloader              % ASF search filters, results, login state
        UpdateContext           % Local stack used to search newer images
        Stack                   % Processed stack (phase_preprocessing.stackStatus)
        UpdateResults = struct([]) % Newer compatible acquisitions found
        UpdateStatus = 'Load the local stack context to search for newer acquisitions.'
        UpdateBusy = false      % An update search/download is running

        % --- Background download process --------------------------------
        Transfer                % Progress of the running download
        TransferProcess = []    % java.lang.Process of the downloader
        TransferTimer = []      % Timer polling the downloader progress
        TransferDirectory = ''  % Control files (manifest, progress, stop)
        TransferLogPath = ''    % Output of the downloader process

        % --- Quality screening and COSMO-SkyMed master ------------------
        Quality = struct('available',false,'message','Complete preprocessing to assess preliminary PSI suitability.')
        CskMaster = ''          % Text of csk_master_selection.json, if any
    end

    methods
        function obj = App(rootDir, projectDir, parent)
            %APP Load the configuration, build the interface and create the engine.
            %   Python and SNAP gpt are resolved automatically; if the resolved paths
            %   differ from the saved ones the configuration is marked as unsaved.
            %   Engine creation errors are shown in the interface instead of aborting.
            previousFolder = pwd;
            restoreFolder = onCleanup(@() cd(previousFolder)); %#ok<NASGU>
            obj.RootDir = char(java.io.File(rootDir).getCanonicalPath());
            if nargin < 2 || isempty(projectDir), projectDir = rootDir; end
            obj.ProjectDir = char(java.io.File(projectDir).getCanonicalPath());
            obj.UiDir = phase_project.uiRuntime( ...
                fullfile(obj.RootDir,'ui','preprocessing'),'preprocessing');
            [loadedConfig, info] = phase_preprocessing.loadConfig(obj.ProjectDir);
            obj.Config = loadedConfig;
            obj.SavedConfig = loadedConfig;
            obj.Quality=phase_project.readPsiQuality(phase_preprocessing.qualityExportFolder(obj.ProjectDir,loadedConfig));
            pythonNotice = '';
            pythonChanged = false;
            try
                [resolvedPython, pythonInfo] = ...
                    phase_preprocessing.resolvePython(obj.Config.python);
                obj.Config.python = resolvedPython;
                pythonChanged = pythonInfo.changed;
                pythonNotice = sprintf('Python %s selected from %s: %s', ...
                    pythonInfo.version, pythonInfo.source, resolvedPython);
            catch ME
                pythonNotice = ['Python 3 is not configured: ' ME.message];
            end
            gptNotice = '';
            gptChanged = false;
            try
                [resolvedGpt,gptInfo] = ...
                    phase_preprocessing.resolveGpt(obj.Config.gptbin_path);
                obj.Config.gptbin_path = resolvedGpt;
                gptChanged = gptInfo.changed;
                if gptInfo.exists
                    gptNotice = ['SNAP gpt selected: ' resolvedGpt];
                else
                    gptNotice = ['SNAP gpt is not present at the configured path: ' resolvedGpt];
                end
            catch ME
                gptNotice = ['SNAP gpt is not configured: ' ME.message];
            end
            obj.IsDirty = ~info.exists || pythonChanged || gptChanged;
            obj.MapBase = phase_preprocessing.mapBase();
            obj.MapFootprints = phase_preprocessing.collectFootprints(obj.ProjectDir);
            if info.exists, obj.MapPolygon = bboxPolygon(obj.Config);
            else, obj.MapPolygon = zeros(0, 2); end
            obj.SlaveFiles = phase_preprocessing.scanSlaves(obj.ProjectDir);
            obj.Downloader = phase_preprocessing.defaultDownloader(obj.ProjectDir, obj.MapPolygon);
            obj.refreshStack();
            obj.UpdateStatus = obj.UpdateContext.message;
            obj.Transfer = defaultTransfer();

            if nargin >= 3 && ~isempty(parent)
                obj.OwnsFigure = false;
                obj.HostContainer = parent;
                obj.UIFigure = ancestor(parent,'figure');
            else
                obj.UIFigure = uifigure('Name', 'PHASE · Preprocessing', ...
                    'Color', [1 1 1], 'Position', centeredPosition(1500, 920));
                obj.UIFigure.UserData = obj;
                obj.UIFigure.CloseRequestFcn = @(~,~) delete(obj);
                obj.HostContainer = obj.UIFigure;
            end
            grid = uigridlayout(obj.HostContainer, [1 1]);
            obj.ContentGrid = grid;
            grid.Padding = [0 0 0 0];
            uiPath = fullfile(obj.UiDir,'index.html');
            obj.HTML = uihtml(grid, 'HTMLSource', uiPath);
            obj.HTML.Layout.Row = 1; obj.HTML.Layout.Column = 1;
            obj.HTML.HTMLEventReceivedFcn = @(~,event) obj.onHtmlEvent(event);
            drawnow;
            obj.sendState();

            try
                obj.appendLog(pythonNotice);
                obj.appendLog(gptNotice);
                obj.appendLog('Initialising the preprocessing engine and map services…');
                obj.Engine = phase_preprocessing.ProcessingEngine( ...
                    obj.ProjectDir,obj.RootDir);
                obj.Engine.ExternalLogCallback = @(message) obj.appendLog(message);
                obj.Engine.ExternalProgressCallback = @(progress) obj.onEngineProgress(progress);
                phase_preprocessing.applyConfig(obj.Engine, obj.Config);
                obj.Status = ternary(obj.IsDirty, 'idle', 'saved');
                obj.StatusDetail = ternary(obj.IsDirty, ...
                    'Review the initial configuration; Start will save it', ...
                    'Configuration loaded; engine ready');
                obj.appendLog('Preprocessing engine ready.');
            catch ME
                obj.Status = 'error'; obj.StatusDetail = ME.message;
                obj.appendLog(['Engine initialisation failed [' ME.identifier ']: ' ME.message]);
                obj.showError('PHASE Preprocessing', ME.message);
            end
            obj.sendState();
        end

        function appendLog(obj, message)
            %APPENDLOG Add a timestamped line to the log and send it to the page.
            message = char(string(message));
            timestamp = char(datetime('now', 'Format', 'HH:mm:ss'));
            entry = struct('time', timestamp, 'message', message);
            obj.Logs{end+1} = entry;
            if ~isempty(obj.HTML) && isvalid(obj.HTML)
                try
                    sendEventToHTMLSource(obj.HTML, 'PhaseLog', entry);
                    drawnow limitrate
                catch
                end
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
            %DELETE Stop any download, delete the engine and remove the interface.
            try, obj.stopDownloadTransfer(true); catch, end
            try
                if ~isempty(obj.Engine) && isvalid(obj.Engine)
                    delete(obj.Engine);
                end
            catch
            end
            try
                if obj.OwnsFigure && ~isempty(obj.UIFigure) && isvalid(obj.UIFigure)
                    obj.UIFigure.CloseRequestFcn = [];
                    obj.UIFigure.UserData = [];
                    delete(obj.UIFigure);
                elseif ~obj.OwnsFigure && ~isempty(obj.ContentGrid) && isvalid(obj.ContentGrid)
                    delete(obj.ContentGrid);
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
                name = lower(char(string(event.HTMLEventName)));
                payload = event.HTMLEventData;
                switch name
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
                    case 'movetonext'
                        if strcmp(obj.Status,'success') && ~obj.OwnsFigure
                            obj.UIFigure.UserData.showSection('stamps');
                        end
                    case 'ready', obj.sendState(); obj.markPageReady();
                    case 'load', obj.loadFromDisk();
                    case 'save', obj.saveFromPayload(payload);
                    case 'start', obj.startFromPayload(payload);
                    case 'stop', obj.stopProcessing();
                    case 'browse', obj.browseFromPayload(payload);
                    case 'openworkdir', openFolder(phase_preprocessing.dataFolder(obj.ProjectDir));
                    case 'importimages', obj.updateFromPayload(payload); obj.importImages();
                    case 'openslavesfolder', obj.updateFromPayload(payload); obj.openSlavesFolder();
                    case 'refreshslaves', obj.refreshLocalData('Local image inventory refreshed.');
                    case 'mapaoichanged', obj.mapAoiChanged(payload);
                    case 'refreshmap', obj.refreshMap();
                    case 'importprojectaoi', obj.importProjectAoi(payload);
                    case 'maptilesrequested', obj.cacheMapTiles(payload);
                    case 'buildquality', obj.buildQualityMap();
                    case 'cskbaselines', obj.previewCskBaselines(payload);
                    case 'openqualityfolder'
                        if obj.Quality.available,openFolder(obj.Quality.folder);end
                    case 'downloadaoichanged', obj.downloadAoiChanged(payload);
                    case 'downloadsearch', obj.searchAsf(payload);
                    case 'downloadlogin', obj.loginAsf(payload);
                    case 'downloadlogout', obj.logoutAsf();
                    case 'downloadselected', obj.downloadSelectedAsf(payload);
                    case 'stopdownload', obj.stopDownloadTransfer(false);
                    case 'retrydownload', obj.retryLastDownload();
                    case 'refreshupdate', obj.refreshUpdateContext();
                    case 'startupdate', obj.startUpdate(payload);
                    case 'restorestack', obj.restoreStack();
                    case 'searchupdate', obj.searchUpdateImages(payload);
                    case 'downloadupdate', obj.downloadUpdateImages(payload);
                    case {'addtrack','selecttrack','renametrack'}, obj.trackAction(name, payload);
                    otherwise, obj.appendLog(['Unknown interface event: ' name]);
                end
            catch ME
                obj.IsRunning = false;
                obj.Status = 'error'; obj.StatusDetail = ME.message;
                obj.appendLog(['Interface action failed [' ME.identifier ']: ' ME.message]);
                obj.showError('PHASE Preprocessing', ME.message);
                obj.sendState();
            end
        end

        %% Tracks
        function trackAction(obj, name, payload)
            %TRACKACTION Add, select or rename a SAR track of the project.
            %   A project covers one area; each track (orbit or sensor) has
            %   its own SNAP stack (phase_project.paths). Changing track
            %   saves the visible configuration first when it was edited.
            if ~isfile(fullfile(obj.ProjectDir,'phase-project.json'))
                error('PHASE_Preprocessing:tracksNeedProject', ...
                    'Tracks need a PHASE project: create or open one from the PHASE hub.');
            end
            if obj.IsRunning || obj.UpdateBusy || ...
                    (isstruct(obj.Transfer) && isfield(obj.Transfer,'active') && obj.Transfer.active)
                error('PHASE_Preprocessing:trackBusy', ...
                    'Wait for the processing run or download to finish before changing track.');
            end
            text = @(field) strtrim(char(string(fieldOr(payload,field,''))));
            % Edits may exist only in the page (its dirty flag) before
            % MATLAB knows of them: either one saves the values sent.
            pageDirty = isstruct(payload) && isfield(payload,'dirty') && logical(payload.dirty);
            if ~strcmp(name,'renametrack') && (obj.IsDirty || pageDirty) && ...
                    isstruct(payload) && isfield(payload,'config')
                obj.saveFromPayload(payload);
            end
            embedded = ~obj.OwnsFigure && isa(obj.UIFigure.UserData,'phase_hub.App');
            if embedded && ~strcmp(name,'renametrack')
                obj.UIFigure.UserData.prepareTrackChange();
            end
            switch name
                case 'addtrack'
                    track = phase_project.addTrack(obj.ProjectDir,text('name'),text('currentName'));
                    obj.appendLog(sprintf('Added track %s (%s); its stack is %s.', ...
                        track.name,track.id,phase_preprocessing.dataFolder(obj.ProjectDir)));
                    obj.reloadTrack();
                case 'selecttrack'
                    phase_project.selectTrack(obj.ProjectDir,text('id'));
                    obj.reloadTrack();
                case 'renametrack'
                    phase_project.renameTrack(obj.ProjectDir,text('id'),text('name'));
                    obj.appendLog(['Track renamed: ' text('name') '.']);
                    obj.sendState();
            end
        end

        function reloadTrack(obj)
            %RELOADTRACK Load the configuration and local data of the active track.
            [cfg, info] = phase_preprocessing.loadConfig(obj.ProjectDir);
            savedCfg = cfg;
            changed = false;
            try
                [cfg.python, pythonInfo] = phase_preprocessing.resolvePython(cfg.python);
                changed = pythonInfo.changed;
            catch
            end
            try
                [cfg.gptbin_path, gptInfo] = phase_preprocessing.resolveGpt(cfg.gptbin_path);
                changed = changed || gptInfo.changed;
            catch
            end
            obj.Config = cfg; obj.SavedConfig = savedCfg;
            obj.IsDirty = ~info.exists || changed;
            obj.Quality = phase_project.readPsiQuality( ...
                phase_preprocessing.qualityExportFolder(obj.ProjectDir,savedCfg));
            obj.MapFootprints = phase_preprocessing.collectFootprints(obj.ProjectDir);
            if info.exists, obj.MapPolygon = bboxPolygon(cfg); else, obj.MapPolygon = zeros(0,2); end
            obj.SlaveFiles = phase_preprocessing.scanSlaves(obj.ProjectDir);
            obj.Downloader = phase_preprocessing.defaultDownloader(obj.ProjectDir, obj.MapPolygon);
            obj.refreshStack();
            obj.UpdateStatus = obj.UpdateContext.message;
            obj.UpdateResults = struct([]);
            obj.Transfer = defaultTransfer();
            if ~isempty(obj.Engine) && isvalid(obj.Engine), obj.applyToEngine(); end
            obj.Logs = {};
            obj.RunStartedAt = [];
            obj.RunProgress = struct('percentage',0,'phase','Ready','elapsedSeconds',0, ...
                'etaSeconds',-1,'etaHighSeconds',-1,'startedAt','','indeterminate',false);
            if ~obj.OwnsFigure && isa(obj.UIFigure.UserData,'phase_hub.App')
                obj.UIFigure.UserData.refreshTrack();
            end
            track = phase_preprocessing.activeTrack(obj.ProjectDir);
            obj.Status = ternary(obj.IsDirty,'idle','saved');
            obj.StatusDetail = ['Track ' track.name];
            obj.appendLog(sprintf('Working on track %s: %s', track.name, ...
                phase_preprocessing.dataFolder(obj.ProjectDir)));
            obj.sendState();
        end

        function state = trackState(obj)
            %TRACKSTATE Tracks of the project for the page.
            state = struct('available',false,'list',struct('id',{},'name',{},'folder',{}),'active','');
            if ~isfile(fullfile(obj.ProjectDir,'phase-project.json')), return; end
            p = phase_project.paths(obj.ProjectDir);
            state = struct('available',true,'list',p.tracks,'active',p.track);
        end

        %% Configuration
        function loadFromDisk(obj)
            %LOADFROMDISK Reload input_preprocessing.mat, discarding unsaved edits.
            if obj.IsRunning, return; end
            [cfg, info] = phase_preprocessing.loadConfig(obj.ProjectDir);
            if ~info.exists
                error('PHASE_Preprocessing:configMissing', ...
                    'No PHASE_Preprocessing/input_preprocessing.mat file exists yet.');
            end
            savedCfg = cfg;
            [cfg.python, pythonInfo] = phase_preprocessing.resolvePython(cfg.python);
            [cfg.gptbin_path,gptInfo] = ...
                phase_preprocessing.resolveGpt(cfg.gptbin_path);
            obj.Config = cfg; obj.SavedConfig = savedCfg;
            obj.Quality=phase_project.readPsiQuality(phase_preprocessing.qualityExportFolder(obj.ProjectDir,savedCfg));
            obj.IsDirty = pythonInfo.changed || gptInfo.changed;
            obj.MapPolygon = bboxPolygon(obj.Config);
            obj.applyToEngine();
            obj.Status = ternary(obj.IsDirty, 'idle', 'saved');
            obj.StatusDetail = ternary(obj.IsDirty, ...
                'Python 3 detected; save the resolved executable path', ...
                'Configuration loaded');
            obj.appendLog(['Loaded configuration: ' info.path]);
            obj.appendLog(sprintf('Python %s selected from %s: %s', ...
                pythonInfo.version, pythonInfo.source, cfg.python));
            if gptInfo.exists
                obj.appendLog(['SNAP gpt selected: ' cfg.gptbin_path]);
            end
            obj.sendState();
        end

        function saveFromPayload(obj, payload)
            %SAVEFROMPAYLOAD Validate and save the configuration sent by the page.
            if obj.IsRunning, return; end
            candidate = obj.configFromPayload(payload);
            [candidate.python, pythonInfo] = ...
                phase_preprocessing.resolvePython(candidate.python);
            [candidate.gptbin_path,gptInfo] = ...
                phase_preprocessing.resolveGpt(candidate.gptbin_path);
            [errors, warnings] = phase_preprocessing.validateConfig(candidate, false);
            if ~isempty(errors)
                error('PHASE_Preprocessing:invalidConfiguration', '%s', strjoin(errors, newline));
            end
            if bboxChanged(obj.Config, candidate), obj.MapPolygon = bboxPolygon(candidate); end
            pathValue = phase_preprocessing.saveConfig(obj.ProjectDir, candidate);
            obj.Config = candidate; obj.SavedConfig = candidate; obj.IsDirty = false;
            obj.applyToEngine();
            obj.Status = 'saved'; obj.StatusDetail = 'Configuration saved and ready';
            obj.appendLog(['Saved configuration: ' pathValue]);
            obj.appendLog(sprintf('Python %s verified: %s', ...
                pythonInfo.version, candidate.python));
            if gptInfo.exists
                obj.appendLog(['SNAP gpt verified: ' candidate.gptbin_path]);
            end
            for k = 1:numel(warnings), obj.appendLog(['Warning: ' warnings{k}]); end
            obj.sendState();
        end

        function updateFromPayload(obj, payload)
            %UPDATEFROMPAYLOAD Accept edits from the page without saving them.
            candidate = obj.configFromPayload(payload);
            if bboxChanged(obj.Config, candidate), obj.MapPolygon = bboxPolygon(candidate); end
            obj.Config = candidate;
            obj.IsDirty = isempty(obj.SavedConfig) || ...
                ~phase_preprocessing.configsEqual(obj.Config, obj.SavedConfig);
        end

        function cfg = configFromPayload(obj, payload)
            %CONFIGFROMPAYLOAD Configuration contained in an event payload.
            if ~isstruct(payload) || ~isfield(payload, 'config')
                error('PHASE_Preprocessing:missingConfig', 'The interface did not send a configuration.');
            end
            cfg = phase_preprocessing.uiToConfig(payload.config, obj.Config);
        end

        function importProjectAoi(obj,payload)
            % Import the requested geographic bounds, never another stack's inputs.
            if obj.IsRunning, return; end
            root = uigetdir(fileparts(obj.ProjectDir),'Select the main folder of a PHASE project');
            if isequal(root,0), return; end
            [~,paths] = phase_project.open(root);
            track = paths.track;
            if numel(paths.tracks)>1
                [index,ok] = listdlg('PromptString','Select source track', ...
                    'SelectionMode','single','ListString',{paths.tracks.name});
                if ~ok, return; end
                track = paths.tracks(index).id;
            end
            [source,info] = phase_preprocessing.loadConfig(root,track);
            if ~info.exists
                error('PHASE:MissingSourceAOI','Save the preprocessing AOI in the source project first.');
            end
            candidate = obj.configFromPayload(payload);
            for name = {'lon_min','lon_max','lat_min','lat_max'}
                candidate.(name{1}) = source.(name{1});
            end
            if candidate.auto_epsg
                candidate.epsg_code = phase_preprocessing.estimateEpsg( ...
                    candidate.lon_min,candidate.lat_min,candidate.lon_max,candidate.lat_max);
            end
            obj.Config = candidate;
            obj.MapPolygon = bboxPolygon(candidate);
            obj.IsDirty = ~phase_preprocessing.configsEqual(candidate,obj.SavedConfig);
            obj.StatusDetail = 'Preprocessing AOI imported';
            obj.sendState();
        end

        function browseFromPayload(obj, payload)
            %BROWSEFROMPAYLOAD Open a file dialog for a DEM or SNAP gpt path field.
            if obj.IsRunning, return; end
            obj.updateFromPayload(payload);
            if ~isstruct(payload) || ~isfield(payload, 'field')
                error('PHASE_Preprocessing:missingBrowseField', 'Browse action has no target field.');
            end
            fieldName = char(string(payload.field));
            if any(strcmp(fieldName, {'dem_file','dem_file_coreg'}))
                [file, folder] = uigetfile({'*.tif;*.tiff','GeoTIFF DEM (*.tif, *.tiff)'}, 'Select external DEM');
                if isequal(file, 0), return; end
                selected = fullfile(folder, file);
            elseif strcmp(fieldName, 'gptbin_path')
                [file, folder] = uigetfile({'gpt*','SNAP gpt executable'; '*.*','All files'}, 'Select SNAP gpt executable');
                if isequal(file, 0), return; end
                selected = fullfile(folder, file);
            else
                error('PHASE_Preprocessing:invalidBrowseField', 'Unsupported path field: %s', fieldName);
            end
            obj.Config.(fieldName) = selected; obj.IsDirty = true;
            obj.Status = 'idle'; obj.StatusDetail = 'Unsaved changes'; obj.sendState();
        end

        function applyToEngine(obj)
            %APPLYTOENGINE Copy the current configuration to the engine.
            obj.requireEngine();
            phase_preprocessing.applyConfig(obj.Engine, obj.Config);
        end

        function requireEngine(obj)
            %REQUIREENGINE Error if the processing engine is not available.
            if isempty(obj.Engine) || ~isvalid(obj.Engine)
                error('PHASE_Preprocessing:engineUnavailable', ...
                    'The preprocessing engine is not available. Restart PHASE.');
            end
        end

        %% Processing run
        function startFromPayload(obj, payload)
            %STARTFROMPAYLOAD Save the visible configuration if needed, then run.
            %   The visible configuration must be valid; unsaved changes are saved
            %   to input_preprocessing.mat before the run starts. Starting again
            %   from the master deletes the processed stack: this is confirmed.
            if obj.IsRunning, return; end
            obj.requireEngine();
            candidate = obj.configFromPayload(payload);
            candidate.update_processed_data = false;
            if ~obj.confirmReprocessing(candidate), return; end
            obj.runProcessing(candidate,sprintf('%s preprocessing from step %d', ...
                constellationLabel(candidate), candidate.first_step),{});
        end

        function proceed = confirmReprocessing(obj, cfg)
            %CONFIRMREPROCESSING Ask before replacing a processed Sentinel-1 stack.
            proceed = true;
            if ~cfg.process_master || ~strcmp(cfg.constellation,'SEN'), return; end
            dates = phase_preprocessing.processedDates(phase_preprocessing.dataFolder(obj.ProjectDir));
            if isempty(dates), return; end
            answer = uiconfirm(obj.UIFigure,sprintf([ ...
                'This track already has a processed stack of %d images.\n\n' ...
                'Processing it again deletes the split, coregistered, interferogram, ' ...
                'intensity, coherence and LIA products and creates them from the images ' ...
                'on this computer. To add new images and keep the products, use Update stack.'], ...
                numel(dates)+1),'Process the whole stack again?', ...
                'Options',{'Process again','Open Update stack','Cancel'}, ...
                'DefaultOption','Open Update stack','CancelOption','Cancel','Icon','warning');
            proceed = strcmp(answer,'Process again');
            if strcmp(answer,'Open Update stack')
                sendEventToHTMLSource(obj.HTML,'ShowPage',struct('id','update'));
            end
        end

        function runProcessing(obj, candidate, detail, newDates)
            %RUNPROCESSING Validate and save CANDIDATE, then run the engine.
            %   DETAIL is shown as status; NEWDATES are the dates that a stack
            %   update adds ({} for an ordinary run).
            %   After a successful run the PSI quality screening is built and the
            %   selected cleanup actions are applied; then the hub (if any) offers the
            %   next stage. A stopped or failed run skips the cleanup.
            restored = phase_preprocessing.restoreHiddenStack(phase_preprocessing.dataFolder(obj.ProjectDir));
            candidate.python = phase_preprocessing.resolvePython(candidate.python);
            candidate.gptbin_path = ...
                phase_preprocessing.resolveGpt(candidate.gptbin_path);
            [errors, warnings] = phase_preprocessing.validateConfig(candidate, true);
            if ~isempty(errors)
                error('PHASE_Preprocessing:invalidConfiguration', '%s', strjoin(errors, newline));
            end
            % Start saves the visible configuration, as in the StaMPS module.
            savedPath = '';
            if ~isempty(phase_preprocessing.activeTrack(obj.ProjectDir)) || isempty(obj.SavedConfig) || ...
                    ~phase_preprocessing.configsEqual(candidate, obj.SavedConfig)
                if bboxChanged(obj.Config, candidate), obj.MapPolygon = bboxPolygon(candidate); end
                savedPath = phase_preprocessing.saveConfig(obj.ProjectDir, candidate);
                obj.SavedConfig = candidate; obj.IsDirty = false;
            end
            obj.Config = candidate; obj.applyToEngine();
            obj.Logs = {}; obj.IsRunning = true; obj.StopRequested = false;
            if ~isempty(savedPath)
                obj.appendLog(['Saved configuration before Start: ' savedPath]);
            end
            if restored > 0
                obj.appendLog('Restored the products set aside by an interrupted stack update.');
            end
            obj.resetRunProgress(newDates);
            obj.Status = 'running';
            obj.StatusDetail = detail;
            obj.sendState();
            for k = 1:numel(warnings), obj.appendLog(['Warning: ' warnings{k}]); end
            obj.appendLog(['Starting ' constellationLabel(candidate) ' preprocessing.']);
            previous = pwd; cleanup = onCleanup(@() cd(previous)); %#ok<NASGU>
            cd(obj.ProjectDir); drawnow;
            mkdirWarning = warning('off','MATLAB:MKDIR:DirectoryExists');
            warningCleanup = onCleanup(@() warning(mkdirWarning)); %#ok<NASGU>
            try
                obj.Engine.run();
                obj.IsRunning = false;
                phase_preprocessing.saveConfig(obj.ProjectDir,candidate);
                if obj.StopRequested
                    obj.Status = 'idle';
                    obj.StatusDetail = 'Preprocessing stopped; cleanup was skipped';
                    obj.finishRunProgress('Stopped after current step',obj.RunProgress.percentage);
                    obj.appendLog('Preprocessing stopped. Selected cleanup actions were not applied.');
                else
                    obj.buildQualityMap();
                    if obj.StopRequested,error('PHASE:ProcessingStopped','Quality screening stopped; cleanup was skipped.');end
                    obj.finalizeProducts(candidate);
                    obj.Status = 'success';
                    obj.StatusDetail = 'Preprocessing completed';
                    obj.finishRunProgress('Preprocessing completed',100);
                end
            catch ME
                try, phase_preprocessing.saveConfig(obj.ProjectDir,candidate); catch, end
                obj.IsRunning = false;
                if obj.StopRequested || strcmp(ME.identifier,'PHASE:ProcessingStopped')
                    obj.Status = 'idle';
                    obj.StatusDetail = 'Processing force-stopped; cleanup was skipped';
                    obj.finishRunProgress('Processing force-stopped',obj.RunProgress.percentage);
                    obj.appendLog('Processing was force-stopped. Partial products from the interrupted SNAP operation may be incomplete; cleanup was skipped.');
                else
                    obj.Status = 'error'; obj.StatusDetail = ME.message;
                    obj.finishRunProgress('Processing failed',obj.RunProgress.percentage);
                    obj.appendLog(['Processing failed [' ME.identifier ']: ' ME.message]);
                end
            end
            obj.refreshStack();
            obj.sendState();
            if strcmp(obj.Status,'success') && ~obj.OwnsFigure && isa(obj.UIFigure.UserData,'phase_hub.App')
                obj.UIFigure.UserData.productsReady('preprocessing');
            end
        end

        function stopProcessing(obj)
            %STOPPROCESSING Force-stop the running SNAP/Python process after confirmation.
            if isempty(obj.Engine) || ~isvalid(obj.Engine), return; end
            answer = uiconfirm(obj.UIFigure, ...
                ['Force-stop the active preprocessing operation now?' newline newline ...
                 'MATLAB will terminate the complete CMD/Python/SNAP process tree. ' ...
                 'The product currently being written may be incomplete and should be recreated.'], ...
                'Force stop preprocessing', ...
                'Options',{'Force stop now','Cancel'}, ...
                'DefaultOption','Cancel','CancelOption','Cancel');
            if ~strcmp(answer,'Force stop now'), return; end
            obj.StopRequested = true;
            obj.Engine.StopFlag = true;
            stopped = false;
            try, stopped = obj.Engine.forceStopActiveProcess(); catch, end
            if stopped
                obj.StatusDetail = 'Force stop sent to CMD, Python and SNAP';
                obj.appendLog('Force stop sent: the active CMD/Python/SNAP process tree was terminated.');
            else
                obj.StatusDetail = 'Force stop requested; interrupting at the next engine yield';
                obj.appendLog('Force stop requested. No active external process was found; PHASE will stop at the next engine yield.');
            end
            obj.sendState();
        end

        function finalizeProducts(obj, cfg)
            %FINALIZEPRODUCTS Remove the outputs the user chose not to keep.
            %   Depending on CFG: source images, coherence and LIA outputs (if not
            %   requested), split/subset, coreg and ifg folders.
            if cfg.remove_slaves_after_processing
                obj.removeSourceImages();
            end
            if ~cfg.generate_coherence
                obj.removeProcessingFolder('coherence','coherence output disabled');
            end
            if ~cfg.generate_lia
                obj.removeProcessingFolder('lia','LIA output disabled');
            end
            if cfg.remove_split_after_processing
                if strcmp(cfg.constellation,'SEN'), folder = 'split'; else, folder = 'subset'; end
                obj.removeProcessingFolder(folder,'selected SNAP cleanup');
            end
            if cfg.remove_coreg_after_processing
                obj.removeProcessingFolder('coreg','selected SNAP cleanup');
            end
            if cfg.remove_ifg_after_processing
                obj.removeProcessingFolder('ifg','selected SNAP cleanup');
            end
        end

        function removeSourceImages(obj)
            %REMOVESOURCEIMAGES Empty the 'slaves' folder of source images.
            %   The images that a stack update left out are kept.
            pathValue = fullfile(phase_preprocessing.dataFolder(obj.ProjectDir),'slaves');
            try
                kept = obj.Engine.UpdateSkip;
                if isempty(kept)
                    if isfolder(pathValue), rmdir(pathValue,'s'); end
                    mkdir(pathValue);
                else
                    files = dir(fullfile(pathValue,'**','*')); files = files(~[files.isdir]);
                    files = setdiff(fullfile({files.folder},{files.name}),kept);
                    if ~isempty(files), delete(files{:}); end
                end
                obj.appendLog(sprintf('Removed downloaded source images from %s.',pathValue));
            catch ME
                obj.appendLog(sprintf('Warning: could not clean source images in %s: %s', ...
                    pathValue,ME.message));
            end
        end

        function removeProcessingFolder(obj, name, reason)
            %REMOVEPROCESSINGFOLDER Delete the data subfolder NAME, logging REASON.
            pathValue = fullfile(phase_preprocessing.dataFolder(obj.ProjectDir),name);
            if ~isfolder(pathValue), return; end
            try
                rmdir(pathValue,'s');
                obj.appendLog(sprintf('Removed %s (%s).',pathValue,reason));
            catch ME
                obj.appendLog(sprintf('Warning: could not remove %s: %s',pathValue,ME.message));
            end
        end

        %% Run progress
        function resetRunProgress(obj, newDates)
            %RESETRUNPROGRESS Start the progress of a new run at 0%.
            obj.RunStartedAt = datetime('now');
            obj.Engine.Clock = phase_preprocessing.startClock( ...
                obj.ProjectDir,obj.Engine.constellation,obj.Config,newDates);
            obj.RunProgress = struct( ...
                'percentage',0, ...
                'phase','Preparing preprocessing', ...
                'elapsedSeconds',0, ...
                'etaSeconds',-1,'etaHighSeconds',-1, ...
                'startedAt',char(datetime(obj.RunStartedAt,'Format',"yyyy-MM-dd'T'HH:mm:ss")), ...
                'indeterminate',false);
            obj.emitRunProgress();
        end

        function onEngineProgress(obj, progress)
            %ONENGINEPROGRESS Engine progress callback: update percentage and ETA.
            %   The remaining time comes from the measured duration of each step
            %   (phase_preprocessing.RunClock) and is a [low high] range. The
            %   percentage follows it and never decreases.
            if ~obj.IsRunning || isempty(obj.RunStartedAt), return; end
            percentage = obj.RunProgress.percentage;
            phase = obj.RunProgress.phase;
            indeterminate = false;
            if isstruct(progress)
                if isfield(progress,'percentage')
                    percentage = max(percentage,double(progress.percentage));
                end
                if isfield(progress,'phase')
                    phase = char(string(progress.phase));
                end
                if isfield(progress,'indeterminate')
                    indeterminate = logical(progress.indeterminate);
                end
            end
            elapsed = max(0,seconds(datetime('now')-obj.RunStartedAt));
            eta = []; if ~isempty(obj.Engine.Clock), eta = obj.Engine.Clock.remaining(); end
            if ~isempty(eta)
                timed = 100*elapsed/max(1,elapsed+mean(eta));
                percentage = max(obj.RunProgress.percentage,min(99,timed));
            elseif percentage < 94
                % Steps have different weights: before any measure show no more
                % than the start of the bar.
                percentage = max(obj.RunProgress.percentage,min(5,percentage));
                eta = [-1 -1];
            else
                eta = [0 60];
            end
            obj.RunProgress.percentage = max(0,min(100,percentage));
            obj.RunProgress.phase = phase;
            obj.RunProgress.elapsedSeconds = elapsed;
            obj.RunProgress.etaSeconds = eta(1);
            obj.RunProgress.etaHighSeconds = eta(2);
            obj.RunProgress.indeterminate = indeterminate;
            obj.StatusDetail = phase;
            obj.emitRunProgress();
        end

        function finishRunProgress(obj, phase, percentage)
            %FINISHRUNPROGRESS Set the final phase text and percentage of a run.
            if isempty(obj.RunStartedAt), return; end
            elapsed = max(0,seconds(datetime('now')-obj.RunStartedAt));
            obj.RunProgress.percentage = max(0,min(100,double(percentage)));
            obj.RunProgress.phase = char(string(phase));
            obj.RunProgress.elapsedSeconds = elapsed;
            if obj.RunProgress.percentage >= 100
                obj.RunProgress.etaSeconds = 0;
            else
                obj.RunProgress.etaSeconds = -1;
            end
            obj.RunProgress.etaHighSeconds = obj.RunProgress.etaSeconds;
            obj.RunProgress.indeterminate = false;
            obj.emitRunProgress();
        end

        function emitRunProgress(obj)
            %EMITRUNPROGRESS Send the progress to the page.
            if isempty(obj.HTML) || ~isvalid(obj.HTML), return; end
            try
                sendEventToHTMLSource(obj.HTML,'PhaseRunProgress',obj.RunProgress);
                drawnow limitrate
            catch
            end
        end

        %% Local images
        function importImages(obj)
            %IMPORTIMAGES Copy or move user-selected images into the 'slaves' folder.
            %   Sentinel-1 ZIP files can be moved or copied; COSMO-SkyMed HDF5 files
            %   are copied. Files already present are skipped.
            if obj.IsRunning, return; end
            isSEN = strcmp(obj.Config.constellation, 'SEN');
            if isSEN
                [files, sourceFolder] = uigetfile({'*.zip','Sentinel-1 ZIP files (*.zip)'}, ...
                    'Select Sentinel-1 images', 'MultiSelect', 'on');
            else
                [files, sourceFolder] = uigetfile({'*.h5','COSMO-SkyMed HDF5 files (*.h5)'}, ...
                    'Select COSMO-SkyMed images', 'MultiSelect', 'on');
            end
            if isequal(files,0), return; end
            if ischar(files), files = {files}; end

            mode = 'Copy';
            if isSEN
                mode = uiconfirm(obj.UIFigure, ...
                    ['Move or copy the selected Sentinel-1 ZIP files into PHASE_Preprocessing/slaves?' newline newline ...
                    'Move avoids duplicating large files. Copy keeps the originals.'], ...
                    'Import Sentinel-1 images', 'Options',{'Move','Copy','Cancel'}, ...
                    'DefaultOption','Move','CancelOption','Cancel');
                if strcmp(mode,'Cancel'), return; end
            end

            destination = obj.slavesFolder();
            if ~isfolder(destination), mkdir(destination); end
            dialog = uiprogressdlg(obj.UIFigure,'Title','Importing images', ...
                'Message','Preparing import…','Value',0);
            cleanup = onCleanup(@() closeProgress(dialog)); %#ok<NASGU>
            imported = 0; skipped = 0; failures = {};
            for k = 1:numel(files)
                dialog.Value = k/numel(files);
                dialog.Message = sprintf('%s %d of %d: %s',mode,k,numel(files),files{k});
                source = fullfile(sourceFolder,files{k});
                target = fullfile(destination,files{k});
                if isfile(target), skipped = skipped + 1; continue; end
                try
                    if strcmp(mode,'Move'), [ok,message] = movefile(source,target);
                    else, [ok,message] = copyfile(source,target); end
                    if ~ok, error('PHASE:ImageImportFailed','%s',message); end
                    imported = imported + 1;
                catch ME
                    failures{end+1} = sprintf('%s: %s',files{k},ME.message); %#ok<AGROW>
                end
            end
            obj.refreshLocalData(sprintf('Imported %d image(s); skipped %d existing file(s).',imported,skipped));
            if ~isempty(failures), obj.showError('Import failed',strjoin(failures,newline)); end
        end

        function openSlavesFolder(obj)
            %OPENSLAVESFOLDER Open the 'slaves' folder in the system file browser.
            folder = obj.slavesFolder();
            if ~isfolder(folder), mkdir(folder); end
            openFolder(folder);
        end

        function refreshLocalData(obj, message)
            %REFRESHLOCALDATA Rescan local images, footprints and update context.
            obj.SlaveFiles = phase_preprocessing.scanSlaves(obj.ProjectDir);
            obj.MapFootprints = phase_preprocessing.collectFootprints(obj.ProjectDir);
            obj.refreshStack();
            if nargin > 1 && ~isempty(message), obj.appendLog(message); end
            obj.sendState();
        end

        function folder = slavesFolder(obj)
            %SLAVESFOLDER Folder holding the source images of the stack.
            folder = fullfile(phase_preprocessing.dataFolder(obj.ProjectDir),'slaves');
        end

        %% ASF search and download
        function downloadAoiChanged(obj, payload)
            %DOWNLOADAOICHANGED Store the AOI polygon drawn on the downloader map.
            if ~isstruct(payload) || ~isfield(payload,'polygon')
                error('PHASE:InvalidDownloaderAOI','The downloader map did not provide a polygon.');
            end
            polygon = numericMatrix(payload.polygon);
            if size(polygon,1) < 3 || size(polygon,2) ~= 2
                error('PHASE:InvalidDownloaderAOI','Draw at least three valid AOI vertices.');
            end
            if ~isequal(polygon(1,:),polygon(end,:)), polygon(end+1,:) = polygon(1,:); end
            obj.Downloader.polygon = polygon;
            obj.Downloader.status = sprintf('Download AOI ready with %d vertices.',size(polygon,1)-1);
            obj.sendState();
        end

        function searchAsf(obj, payload)
            %SEARCHASF Search Sentinel-1 products on ASF for the download AOI.
            %   Writes search_request.json and runs downloadasf/controller.py search;
            %   the results are read back with readAsfSearch.
            if isstruct(payload) && isfield(payload,'config'), obj.updateFromPayload(payload); end
            if ~isstruct(payload) || ~isfield(payload,'filters')
                error('PHASE:MissingASFFilters','Downloader filters were not provided.');
            end
            if size(obj.Downloader.polygon,1) < 4
                error('PHASE:MissingDownloaderAOI','Draw a download AOI before searching ASF.');
            end
            filters = normalizeFilters(payload.filters,obj.Downloader.filters);
            request = buildSearchRequest(filters,obj.Downloader.polygon);
            obj.Downloader.filters = filters;
            obj.Downloader.busy = true; obj.Downloader.progress = 0;
            obj.Downloader.status = 'Searching ASF…'; obj.sendState();
            try
                asfFolder = fullfile(obj.ProjectDir,'downloadasf');
                deleteIfExists(fullfile(asfFolder,'search_summary.json'));
                deleteIfExists(fullfile(asfFolder,'download_data.json'));
                writeJson(fullfile(asfFolder,'search_request.json'),request);
                controller = fullfile(obj.RootDir,'python','downloadasf','controller.py');
                [status,output] = obj.runPython(controller,{'search'});
                if status ~= 0, error('PHASE:ASFSearchFailed','%s',strtrim(output)); end
                if ~isfile(fullfile(asfFolder,'search_summary.json')) || ...
                        ~isfile(fullfile(asfFolder,'download_data.json'))
                    error('PHASE:ASFSearchFailed','The ASF backend returned no search result files. %s',strtrim(output));
                end
                backupAsfFiles(obj.ProjectDir);
                search = phase_preprocessing.readAsfSearch(obj.ProjectDir);
                obj.Downloader.results = search.results;
                obj.Downloader.count = search.count;
                obj.Downloader.totalSizeGB = search.totalSizeGB;
                obj.Downloader.recommended = search.recommended;
                obj.Downloader.status = sprintf('ASF returned %d product(s), %.2f GB.', ...
                    search.count,search.totalSizeGB);
                obj.Downloader.busy = false; obj.Downloader.progress = 100;
                obj.appendLog(obj.Downloader.status); obj.sendState();
            catch ME
                obj.Downloader.busy = false; obj.Downloader.status = ['Search failed: ' ME.message];
                obj.sendState(); rethrow(ME);
            end
        end

        function loginAsf(obj, payload)
            %LOGINASF Check the Earthdata credentials with the ASF backend.
            if ~isstruct(payload) || ~isfield(payload,'username') || ~isfield(payload,'password')
                error('PHASE:MissingEarthdataCredentials','Earthdata username and password are required.');
            end
            username = strtrim(char(string(payload.username)));
            password = char(string(payload.password));
            if isempty(username) || isempty(password)
                error('PHASE:MissingEarthdataCredentials','Earthdata username and password are required.');
            end
            obj.Downloader.busy = true; obj.Downloader.status = 'Checking Earthdata credentials…'; obj.sendState();
            try
                writeJson(fullfile(obj.ProjectDir,'downloadasf','login_request.json'), ...
                    struct('username',username,'password',password));
                controller = fullfile(obj.RootDir,'python','downloadasf','controller.py');
                [status,output] = obj.runPython(controller,{'login'});
                resultPath = fullfile(obj.ProjectDir,'downloadasf','login_result.json');
                if status ~= 0 || ~isfile(resultPath)
                    error('PHASE:EarthdataLoginFailed','%s',strtrim(output));
                end
                result = jsondecode(fileread(resultPath));
                if ~isfield(result,'status') || ~strcmp(string(result.status),"success")
                    error('PHASE:EarthdataLoginFailed','Earthdata rejected the credentials.');
                end
                obj.Downloader.loggedIn = true; obj.Downloader.username = username;
                obj.Downloader.status = ['Signed in as ' username '.']; obj.Downloader.busy = false;
                obj.appendLog(['Earthdata login verified for ' username '.']); obj.sendState();
            catch ME
                obj.Downloader.loggedIn = false; obj.Downloader.username = '';
                obj.Downloader.busy = false; obj.Downloader.status = ['Login failed: ' ME.message];
                obj.sendState(); rethrow(ME);
            end
        end

        function logoutAsf(obj)
            %LOGOUTASF Forget the Earthdata credentials.
            deleteIfExists(fullfile(obj.ProjectDir,'downloadasf','login_result.json'));
            deleteIfExists(fullfile(obj.ProjectDir,'downloadasf','login_request.json'));
            obj.Downloader.loggedIn = false; obj.Downloader.username = '';
            obj.Downloader.status = 'Signed out from Earthdata.'; obj.sendState();
        end

        function downloadSelectedAsf(obj, payload)
            %DOWNLOADSELECTEDASF Download the selected ASF products after confirmation.
            %   The products must share path, frame and direction.
            if ~obj.Downloader.loggedIn
                error('PHASE:EarthdataLoginRequired','Sign in to Earthdata before downloading.');
            end
            names = payloadNames(payload);
            products = obj.Downloader.results;
            if isempty(products) || isempty(names)
                error('PHASE:NoASFSelection','Select at least one ASF result.');
            end
            selected = products(ismember(string({products.sceneName}),names));
            validateCompatibleSelection(selected);
            existing = countExisting(obj.slavesFolder(),selected);
            message = sprintf(['Download %d selected Sentinel-1 image(s)?\n\nTotal size: %.2f GB\n' ...
                'Already in slaves: %d\nNew downloads: %d\n\n' ...
                'Completed files are kept, interrupted .part files can be resumed, ' ...
                'and no other ZIP in slaves will be removed.'], ...
                numel(selected),sum([selected.sizeGB]),existing,numel(selected)-existing);
            answer = uiconfirm(obj.UIFigure,message,'Confirm ASF download', ...
                'Options',{'Download','Cancel'},'DefaultOption','Download','CancelOption','Cancel');
            if ~strcmp(answer,'Download'), return; end

            saveAsfSelection(obj.ProjectDir,selected);
            entries = initialDownloadEntries(obj.ProjectDir, selected);
            obj.startDownloadTransfer('initial', entries);
        end

        %% Stack update
        function refreshStack(obj)
            %REFRESHSTACK Reload the processed stack and the search context.
            obj.UpdateContext = phase_preprocessing.sentinelUpdateContext(obj.ProjectDir);
            try
                obj.Stack = phase_preprocessing.stackStatus(obj.ProjectDir,obj.Config);
                obj.Stack.estimate = [];
                if obj.Stack.canUpdate && ~isempty(obj.Stack.newDates)
                    cfg = phase_preprocessing.updateConfig(obj.Config,obj.Stack);
                    clock = phase_preprocessing.startClock(obj.ProjectDir,'SEN',cfg,obj.Stack.newDates);
                    obj.Stack.estimate = clock.remaining();
                end
            catch ME
                obj.Stack = struct('exists',false,'canUpdate',false, ...
                    'blocker',['The stack could not be read: ' ME.message]);
            end
        end

        function restoreStack(obj)
            %RESTORESTACK Put back what an interrupted update set aside.
            if obj.IsRunning, return; end
            moved = phase_preprocessing.restoreHiddenStack(phase_preprocessing.dataFolder(obj.ProjectDir));
            obj.refreshLocalData(sprintf('Stack restored: %d item(s) put back.',moved));
        end

        function startUpdate(obj, payload)
            %STARTUPDATE Add the new images to the stack, or finish the last run.
            %   The settings fixed by the stack replace those of the form. With
            %   payload.finish the last run is resumed on the whole stack.
            if obj.IsRunning, return; end
            obj.requireEngine();
            candidate = obj.configFromPayload(payload);
            stack = phase_preprocessing.stackStatus(obj.ProjectDir,candidate);
            finish = isfield(payload,'finish') && logical(payload.finish);
            if ~stack.canUpdate, error('PHASE:StackUpdateBlocked','%s',stack.blocker); end
            if finish && stack.finishStep == 0
                error('PHASE:NothingToFinish','The last run is already complete.');
            elseif ~finish && isempty(stack.newDates)
                error('PHASE:NoNewImages','There are no new images to add. Search or import them first.');
            end
            candidate = phase_preprocessing.updateConfig(candidate,stack,finish);
            skipped = stack.images(~strcmp({stack.images.status},'new'));
            obj.Engine.UpdateSkip = {skipped.path};
            reset = onCleanup(@() obj.leaveUpdateMode()); %#ok<NASGU>
            if finish
                detail = sprintf('Finishing the stack from step %d',stack.finishStep);
            else
                detail = sprintf('Adding %d date(s) to the stack',numel(stack.newDates));
            end
            obj.runProcessing(candidate,detail,stack.newDates);
        end

        function leaveUpdateMode(obj)
            %LEAVEUPDATEMODE The next Start is an ordinary run again.
            obj.Config.update_processed_data = false;
            if ~isempty(obj.SavedConfig), obj.SavedConfig.update_processed_data = false; end
            if ~isempty(obj.Engine) && isvalid(obj.Engine)
                obj.Engine.UpdateSkip = {}; obj.Engine.update_processed_data_SEN = 0;
            end
            obj.refreshLocalData('');
        end

        function refreshUpdateContext(obj)
            %REFRESHUPDATECONTEXT Reload the local stack used for update searches.
            obj.refreshStack();
            obj.UpdateStatus = obj.UpdateContext.message;
            obj.sendState();
        end

        function searchUpdateImages(obj, payload)
            %SEARCHUPDATEIMAGES Search ASF for compatible acquisitions newer than the stack.
            %   Runs python/scripts/search_update_sentinel1_images.py between the
            %   latest local acquisition and the chosen end date.
            obj.refreshStack();
            if ~obj.UpdateContext.available, error('PHASE:UpdateContextMissing','%s',obj.UpdateContext.message); end
            if ~isstruct(payload) || ~isfield(payload,'endDate')
                error('PHASE:UpdateEndDateMissing','Choose the update search end date.');
            end
            endDate = regexprep(char(string(payload.endDate)),'[^0-9]','');
            if numel(endDate) ~= 8, error('PHASE:InvalidUpdateEndDate','Use a valid update end date.'); end
            if datetime(endDate,'InputFormat','yyyyMMdd') < datetime(obj.UpdateContext.latestDate,'InputFormat','yyyyMMdd')
                error('PHASE:InvalidUpdateRange','The end date cannot precede the latest local acquisition.');
            end
            obj.UpdateBusy = true; obj.UpdateStatus = 'Searching ASF for newer compatible scenes…'; obj.sendState();
            outputPath = [tempname '.json']; cleanup = onCleanup(@() deleteIfExists(outputPath)); %#ok<NASGU>
            script = fullfile(obj.RootDir,'python','scripts','search_update_sentinel1_images.py');
            arguments = {'--reference',obj.UpdateContext.referenceZip, ...
                '--start-date',obj.UpdateContext.latestDate,'--end-date',endDate, ...
                '--exclude-dates',strjoin(obj.UpdateContext.localDates,','), ...
                '--output',outputPath};
            try
                [status,output] = obj.runPython(script,arguments);
                if status ~= 0 || ~isfile(outputPath), error('PHASE:UpdateSearchFailed','%s',strtrim(output)); end
                data = jsondecode(fileread(outputPath));
                if isfield(data,'results'), obj.UpdateResults = normalizeUpdateResults(data.results);
                else, obj.UpdateResults = struct([]); end
                obj.UpdateBusy = false;
                obj.UpdateStatus = sprintf('Found %d newer compatible image(s).',numel(obj.UpdateResults));
                obj.appendLog(obj.UpdateStatus); obj.sendState();
            catch ME
                obj.UpdateBusy = false; obj.UpdateStatus = ['Update search failed: ' ME.message];
                obj.sendState(); rethrow(ME);
            end
        end

        function downloadUpdateImages(obj, payload)
            %DOWNLOADUPDATEIMAGES Download the selected update acquisitions.
            if ~obj.Downloader.loggedIn
                error('PHASE:EarthdataLoginRequired','Sign in to Earthdata before downloading update images.');
            end
            names = payloadNames(payload);
            if isempty(names) || isempty(obj.UpdateResults)
                error('PHASE:NoUpdateSelection','Select at least one update image.');
            end
            selected = obj.UpdateResults(ismember(string({obj.UpdateResults.sceneName}),names));
            if isempty(selected), error('PHASE:NoUpdateSelection','Select at least one update image.'); end
            entries = updateDownloadEntries(selected);
            obj.startDownloadTransfer('update', entries);
        end

        %% Background downloads
        function startDownloadTransfer(obj, kind, entries)
            %STARTDOWNLOADTRANSFER Start python/scripts/phase_download_manager.py.
            %   KIND is 'initial' or 'update'; ENTRIES lists name, url and sizeBytes.
            %   The process runs in the background and exchanges control files
            %   (manifest, progress, result, stop request) in TransferDirectory; a
            %   timer polls its progress. The manifest is also kept in downloadasf so
            %   an interrupted download can be retried.
            if isstruct(obj.Transfer) && isfield(obj.Transfer,'active') && obj.Transfer.active
                error('PHASE:DownloadAlreadyRunning', ...
                    'A PHASE image download is already running. Stop it before starting another.');
            end
            if isempty(entries)
                error('PHASE:NoDownloadEntries','The selected images contain no download URLs.');
            end

            pythonExecutable = phase_preprocessing.resolvePython(obj.Config.python);
            transferBase = fullfile(obj.ProjectDir,'downloadasf');
            if ~isfolder(transferBase), mkdir(transferBase); end
            % Keep transfer control files with the writable project rather
            % than MATLAB's system tempdir (which can resolve to C:\ on Windows).
            obj.TransferDirectory = tempname(transferBase);
            mkdir(obj.TransferDirectory);
            manifestPath = fullfile(obj.TransferDirectory,'manifest.json');
            progressPath = fullfile(obj.TransferDirectory,'progress.json');
            resultPath = fullfile(obj.TransferDirectory,'result.json');
            stopPath = fullfile(obj.TransferDirectory,'stop.request');
            obj.TransferLogPath = fullfile(obj.TransferDirectory,'download.log');
            writeJson(manifestPath,struct('files',{entries}));
            persistentManifest = fullfile(obj.ProjectDir,'downloadasf','last_download_manifest.json');
            writeJson(persistentManifest,struct('kind',kind,'files',{entries}));

            script = fullfile(obj.RootDir,'python','scripts','phase_download_manager.py');
            credentials = fullfile(obj.ProjectDir,'downloadasf','login_request.json');
            parts = {pythonExecutable,script,'--manifest',manifestPath, ...
                '--destination',obj.slavesFolder(),'--credentials',credentials, ...
                '--progress',progressPath,'--output',resultPath, ...
                '--stop',stopPath,'--kind',kind};
            command = java.util.ArrayList();
            for k = 1:numel(parts)
                command.add(java.lang.String(char(string(parts{k}))));
            end

            try
                builder = java.lang.ProcessBuilder(command);
                builder.directory(java.io.File(obj.RootDir));
                builder.redirectErrorStream(true);
                builder.redirectOutput(java.io.File(obj.TransferLogPath));
                obj.TransferProcess = builder.start();
            catch ME
                cleanupTransferDirectory(obj.TransferDirectory);
                obj.TransferDirectory = '';
                error('PHASE:DownloadLaunchFailed', ...
                    'Could not launch the background downloader: %s',ME.message);
            end

            obj.Transfer = defaultTransfer();
            obj.Transfer.active = true;
            obj.Transfer.canStop = true;
            obj.Transfer.kind = kind;
            obj.Transfer.phase = 'preparing';
            obj.Transfer.totalFiles = numel(entries);
            obj.Transfer.message = sprintf('Preparing %d image download(s)…',numel(entries));
            if strcmp(kind,'initial')
                obj.Downloader.busy = true;
                obj.Downloader.progress = 0;
                obj.Downloader.status = obj.Transfer.message;
            else
                obj.UpdateBusy = true;
                obj.UpdateStatus = obj.Transfer.message;
            end

            obj.TransferTimer = timer('ExecutionMode','fixedSpacing', ...
                'Period',0.4,'BusyMode','drop', ...
                'TimerFcn',@(~,~) obj.pollDownloadTransfer());
            start(obj.TransferTimer);
            obj.appendLog(sprintf('Started background %s download of %d image(s).', ...
                kind,numel(entries)));
            obj.sendState();
        end

        function pollDownloadTransfer(obj)
            %POLLDOWNLOADTRANSFER Timer callback: read progress, finish when done.
            if ~isstruct(obj.Transfer) || ~obj.Transfer.active, return; end
            previousCompleted = obj.Transfer.completedFiles;
            progressPath = fullfile(obj.TransferDirectory,'progress.json');
            if isfile(progressPath)
                try
                    progress = jsondecode(fileread(progressPath));
                    obj.Transfer = mergeTransferProgress(obj.Transfer,progress);
                catch
                end
            end
            if obj.Transfer.completedFiles ~= previousCompleted
                % Inventory/footprint refresh must never prevent process
                % finalisation. A malformed ZIP/metadata sidecar used to make
                % this timer callback abort here and leave the UI permanently
                % busy even though the Python downloader had already exited.
                try
                    obj.SlaveFiles = phase_preprocessing.scanSlaves(obj.ProjectDir);
                    obj.MapFootprints = phase_preprocessing.collectFootprints(obj.ProjectDir);
                    obj.refreshStack();
                catch ME
                    obj.appendLog(['Download inventory refresh warning: ' ME.message]);
                end
            end
            if strcmp(obj.Transfer.kind,'initial')
                obj.Downloader.progress = obj.Transfer.percentage;
                obj.Downloader.status = obj.Transfer.message;
            else
                obj.UpdateStatus = obj.Transfer.message;
            end

            alive = false;
            try, alive = obj.TransferProcess.isAlive(); catch, end
            if alive
                obj.sendState();
            else
                obj.finishDownloadTransfer();
            end
        end

        function finishDownloadTransfer(obj)
            %FINISHDOWNLOADTRANSFER Read the downloader result and reset the state.
            %   Completed files are kept; failures are logged and can be retried.
            resultPath = fullfile(obj.TransferDirectory,'result.json');
            result = struct('status','failed','failedCount',1);
            if isfile(resultPath)
                try, result = jsondecode(fileread(resultPath)); catch, end
            end
            obj.preserveTransferDiagnostics();
            status = char(string(result.status));
            countFields = {'completedFiles','downloadedCount','skippedCount','failedCount'};
            targetFields = {'completedFiles','downloadedFiles','skippedFiles','failedFiles'};
            for k = 1:numel(countFields)
                if isfield(result,countFields{k})
                    obj.Transfer.(targetFields{k}) = double(result.(countFields{k}));
                end
            end
            obj.Transfer.active = false;
            obj.Transfer.canStop = false;
            obj.Transfer.phase = status;
            if strcmp(status,'completed')
                obj.Transfer.percentage = 100;
                obj.Transfer.message = sprintf('Completed %d of %d images.', ...
                    obj.Transfer.completedFiles,obj.Transfer.totalFiles);
            elseif strcmp(status,'stopped')
                obj.Transfer.message = sprintf('Stopped after %d of %d images.', ...
                    obj.Transfer.completedFiles,obj.Transfer.totalFiles);
            else
                failedCount = 1;
                if isfield(result,'failedCount'), failedCount = double(result.failedCount); end
                obj.Transfer.failedFiles = max(obj.Transfer.failedFiles,failedCount);
                obj.Transfer.message = sprintf([ ...
                    '%d image download(s) failed. Completed files were kept; ' ...
                    'use Retry pending downloads to resume.'],failedCount);
                if isfield(result,'failed') && ~isempty(result.failed)
                    failures = result.failed;
                    for failureIndex = 1:numel(failures)
                        try
                            obj.appendLog(sprintf('Downloader failed: %s — %s', ...
                                char(string(failures(failureIndex).name)), ...
                                char(string(failures(failureIndex).message))));
                        catch
                        end
                    end
                end
                if isfile(obj.TransferLogPath)
                    try
                        logText = strtrim(fileread(obj.TransferLogPath));
                        if ~isempty(logText), obj.appendLog(['Downloader: ' logText]); end
                    catch
                    end
                end
            end

            if strcmp(obj.Transfer.kind,'initial')
                obj.Downloader.busy = false;
                obj.Downloader.progress = obj.Transfer.percentage;
                obj.Downloader.status = obj.Transfer.message;
            else
                obj.UpdateBusy = false;
                obj.UpdateStatus = obj.Transfer.message;
            end
            obj.disposeTransferTimer();
            obj.TransferProcess = [];
            try
                obj.refreshLocalData(obj.Transfer.message);
            catch ME
                obj.appendLog(['Final download inventory refresh warning: ' ME.message]);
                % The transfer state must still reach the UI even if one
                % optional footprint/ZIP inspection fails.
                obj.sendState();
            end
            cleanupTransferDirectory(obj.TransferDirectory);
            obj.TransferDirectory = '';
            obj.TransferLogPath = '';
        end

        function retryLastDownload(obj)
            %RETRYLASTDOWNLOAD Restart the last download; completed files are skipped.
            if isstruct(obj.Transfer) && isfield(obj.Transfer,'active') && obj.Transfer.active
                error('PHASE:DownloadAlreadyRunning','A download is already running.');
            end
            manifestPath = fullfile(obj.ProjectDir,'downloadasf','last_download_manifest.json');
            if ~isfile(manifestPath)
                error('PHASE:NoDownloadToRetry','No previous download manifest is available.');
            end
            manifest = jsondecode(fileread(manifestPath));
            if ~isfield(manifest,'files') || isempty(manifest.files)
                error('PHASE:NoDownloadToRetry','The previous download manifest is empty.');
            end
            kind = 'initial';
            if isfield(manifest,'kind'), kind = char(string(manifest.kind)); end
            obj.appendLog('Retrying pending downloads; completed ZIP files will be skipped.');
            obj.startDownloadTransfer(kind,manifest.files);
        end

        function preserveTransferDiagnostics(obj)
            %PRESERVETRANSFERDIAGNOSTICS Copy the control files and log to downloadasf.
            diagnosticsDir = fullfile(obj.ProjectDir,'downloadasf');
            if ~isfolder(diagnosticsDir), mkdir(diagnosticsDir); end
            sources = { ...
                fullfile(obj.TransferDirectory,'manifest.json'), ...
                fullfile(obj.TransferDirectory,'progress.json'), ...
                fullfile(obj.TransferDirectory,'result.json'), ...
                obj.TransferLogPath};
            names = {'last_download_manifest_runtime.json', ...
                'last_download_progress.json','last_download_result.json', ...
                'last_download.log'};
            for diagnosticIndex = 1:numel(sources)
                try
                    if ~isempty(sources{diagnosticIndex}) && isfile(sources{diagnosticIndex})
                        copyfile(sources{diagnosticIndex}, ...
                            fullfile(diagnosticsDir,names{diagnosticIndex}),'f');
                    end
                catch
                end
            end
        end

        function stopDownloadTransfer(obj, closing)
            %STOPDOWNLOADTRANSFER Stop the downloader, keeping partial files.
            %   With CLOSING true (app being deleted) nothing is logged or refreshed.
            if nargin < 2, closing = false; end
            if isempty(obj.Transfer) || ~isstruct(obj.Transfer) || ~obj.Transfer.active
                obj.disposeTransferTimer();
                return;
            end
            stopPath = fullfile(obj.TransferDirectory,'stop.request');
            try
                writeJson(stopPath,struct('requested',true));
            catch
            end
            try
                if obj.TransferProcess.isAlive()
                    obj.TransferProcess.destroyForcibly();
                end
            catch
            end
            obj.Transfer.active = false;
            obj.Transfer.canStop = false;
            obj.Transfer.phase = 'stopped';
            obj.Transfer.message = sprintf('Stopped after %d of %d images; partial files were kept.', ...
                obj.Transfer.completedFiles,obj.Transfer.totalFiles);
            if strcmp(obj.Transfer.kind,'initial')
                obj.Downloader.busy = false;
                obj.Downloader.status = obj.Transfer.message;
            else
                obj.UpdateBusy = false;
                obj.UpdateStatus = obj.Transfer.message;
            end
            obj.disposeTransferTimer();
            obj.TransferProcess = [];
            if ~closing
                obj.appendLog(obj.Transfer.message);
                obj.refreshLocalData(obj.Transfer.message);
            end
            cleanupTransferDirectory(obj.TransferDirectory);
            obj.TransferDirectory = '';
            obj.TransferLogPath = '';
        end

        function disposeTransferTimer(obj)
            %DISPOSETRANSFERTIMER Stop and delete the polling timer.
            try
                if ~isempty(obj.TransferTimer) && isvalid(obj.TransferTimer)
                    stop(obj.TransferTimer);
                    delete(obj.TransferTimer);
                end
            catch
            end
            obj.TransferTimer = [];
        end

        %% Map and area of interest
        function mapAoiChanged(obj, payload)
            %MAPAOICHANGED Store the AOI polygon drawn on the map and its bounds.
            %   With automatic EPSG, the output CRS is updated from the new bounds.
            if obj.IsRunning, return; end
            if ~isstruct(payload) || ~isfield(payload, 'polygon') || ~isfield(payload, 'bbox')
                error('PHASE_Preprocessing:invalidMapAOI', 'The map did not provide polygon and bounding-box data.');
            end
            polygon = numericMatrix(payload.polygon);
            bbox = payload.bbox;
            required = {'minLon','maxLon','minLat','maxLat'};
            if size(polygon, 1) < 3 || size(polygon, 2) ~= 2 || ...
                    ~all(cellfun(@(name) isfield(bbox, name), required))
                error('PHASE_Preprocessing:invalidMapAOI', 'Draw a polygon with at least three valid vertices.');
            end
            values = cellfun(@(name) double(bbox.(name)), required);
            if any(~isfinite(values)) || values(1) >= values(2) || values(3) >= values(4)
                error('PHASE_Preprocessing:invalidMapBounds', 'The polygon bounding box is invalid.');
            end
            if ~isequal(polygon(1,:), polygon(end,:)), polygon(end+1,:) = polygon(1,:); end
            obj.MapPolygon = polygon;
            obj.Config.lon_min = values(1); obj.Config.lon_max = values(2);
            obj.Config.lat_min = values(3); obj.Config.lat_max = values(4);
            if obj.Config.auto_epsg
                obj.Config.epsg_code = phase_preprocessing.estimateEpsg( ...
                    values(1),values(3),values(2),values(4));
            end
            obj.IsDirty = isempty(obj.SavedConfig) || ...
                ~phase_preprocessing.configsEqual(obj.Config, obj.SavedConfig);
            obj.Status = 'idle'; obj.StatusDetail = 'AOI polygon updated; save the new bounding box';
            if ~isempty(obj.Engine) && isvalid(obj.Engine)
                phase_preprocessing.applyConfig(obj.Engine, obj.Config);
            end
            obj.appendLog(sprintf('AOI polygon updated: lon %.6f..%.6f, lat %.6f..%.6f.', ...
                values(1), values(2), values(3), values(4)));
            if obj.Config.auto_epsg
                obj.appendLog(sprintf('Output CRS automatically updated to EPSG:%d.', ...
                    obj.Config.epsg_code));
            end
            obj.sendState();
        end

        function refreshMap(obj)
            %REFRESHMAP Reload the footprints of the local images.
            obj.MapFootprints = phase_preprocessing.collectFootprints(obj.ProjectDir);
            obj.appendLog(sprintf('Map refreshed with %d footprint(s).', numel(obj.MapFootprints)));
            obj.sendState();
        end

        function cacheMapTiles(obj, payload)
            %CACHEMAPTILES Download satellite map tiles requested by the page.
            %   Runs python/scripts/cache_phase_map_tiles.py (at most 120 tiles per
            %   request). On failure the page falls back to the vector map.
            if obj.MapTileBusy || ~isstruct(payload) || ~isfield(payload,'requests')
                return;
            end
            requests = payload.requests;
            if isempty(requests), return; end
            if numel(requests) > 120
                obj.appendLog('Map tile request ignored because it exceeded the safe batch limit.');
                return;
            end

            obj.MapTileBusy = true;
            requestPath = [tempname '.json']; outputPath = [tempname '.json'];
            cleanup = onCleanup(@() cleanupFiles({requestPath,outputPath})); %#ok<NASGU>
            try
                writeJson(requestPath,struct('requests',{requests}));
                cacheRoot = fullfile(obj.UiDir,'map_tiles');
                if ~isfolder(cacheRoot), mkdir(cacheRoot); end
                script = fullfile(obj.RootDir,'python','scripts','cache_phase_map_tiles.py');
                [status,output] = obj.runPython(script,{'--cache-root',cacheRoot, ...
                    '--requests',requestPath,'--output',outputPath});
                if status ~= 0 || ~isfile(outputPath)
                    error('PHASE:MapTileCacheFailed','%s',strtrim(output));
                end
                result = jsondecode(fileread(outputPath));
                keys = successfulTileKeys(result);
                failedCount = 0;
                if isfield(result,'failed'), failedCount = numel(result.failed); end
                sendEventToHTMLSource(obj.HTML,'MapTilesReady', ...
                    struct('keys',{keys},'failedCount',failedCount));
                if failedCount > 0
                    obj.appendLog(sprintf('Satellite map cache loaded %d tile(s); %d failed.', ...
                        numel(keys),failedCount));
                end
            catch ME
                obj.appendLog(['Satellite background unavailable; using vector fallback: ' ME.message]);
                try
                    sendEventToHTMLSource(obj.HTML,'MapTilesReady', ...
                        struct('keys',{{}},'failedCount',numel(requests)));
                catch
                end
            end
            obj.MapTileBusy = false;
        end

        %% Quality screening and COSMO-SkyMed baselines
        function buildQualityMap(obj)
            %BUILDQUALITYMAP Run the preliminary PSI suitability screening.
            %   Runs snap2stamps/bin/phase_psi_quality.py on the StaMPS export of the
            %   saved configuration (stack coverage, amplitude stability, coherence,
            %   terrain mapping risk) and saves its figure. Failures are logged and
            %   never fail the preprocessing run.
            if obj.IsRunning,return;end
            cfg=obj.SavedConfig;
            obj.requireEngine();obj.StopRequested=false;obj.Engine.StopFlag=false;
            obj.IsRunning=true;previousStatus=obj.Status;previousDetail=obj.StatusDetail;
            previousProgress=obj.RunProgress;obj.RunProgress.phase='Assessing PSI suitability';
            obj.RunProgress.percentage=94;obj.RunProgress.indeterminate=true;
            obj.Status='running';obj.StatusDetail='Assessing preliminary PSI suitability';obj.sendState();
            obj.appendLog('Assessing stack coverage, amplitude stability, interferogram coherence and terrain mapping risk.');
            folder=tempname;mkdir(folder);path=fullfile(folder,'request.json');
            cleanup=onCleanup(@()removeQualityTemporary(folder)); %#ok<NASGU>
            try
                [export,master,resolution]=phase_preprocessing.qualityExportFolder(obj.ProjectDir,cfg);
                if isempty(export),error('PHASE:PsiQualityExport','%s',resolution.message);end
                request=struct('project',phase_preprocessing.dataFolder(obj.ProjectDir), ...
                    'master',master,'masterResolution',resolution,'sensor',cfg.constellation, ...
                    'bounds',[cfg.lon_min cfg.lon_max cfg.lat_min cfg.lat_max], ...
                    'demName',cfg.dem_name,'demFile',cfg.dem_file,'gpt',cfg.gptbin_path);
                area=fullfile(export,'phase_preprocessing_aoi.json');
                if isfile(area)
                    provenance=jsondecode(fileread(area));request.bounds=provenance.requestedBounds;
                end
                obj.appendLog(sprintf('Quality screening master: %s (%s). Export: %s',master,resolution.source,export));
                writeJson(path,request);
                script=fullfile(obj.RootDir,'python','snap2stamps','bin','phase_psi_quality.py');
                parts={phase_preprocessing.resolvePython(cfg.python),script,'--request',path};
                command=strjoin(cellfun(@quoteCommandArgument,parts,'UniformOutput',false),' ');
                if ispc,launch=fullfile(folder,'quality.cmd');else,launch=fullfile(folder,'quality.sh');end
                fid=fopen(launch,'w');fileCleanup=onCleanup(@()fclose(fid));
                if ispc,fprintf(fid,'@echo off\r\n%s\r\n',command);else,fprintf(fid,'#!/bin/bash\n%s\n',command);end
                clear fileCleanup
                [status,output]=phase_preprocessing.runCommandLive(obj.Engine,launch,'PSI quality screening',94,99,1,1);
                if status~=0
                    obj.appendLog(strtrim(output));
                    error('PHASE:PsiQualityFailed','Quality screening could not be completed. See the run monitor for details.');
                end
                obj.Quality=phase_project.readPsiQuality(export);
                if ~obj.Quality.available,error('PHASE:PsiQualityFailed','%s',obj.Quality.message);end
                phase_preprocessing.exportQualityFigure(obj.Quality);
                obj.appendLog(['Preliminary PSI suitability saved: ' obj.Quality.folder]);
                obj.appendLog(['Terrain screening: ' obj.Quality.geometry.message]);
            catch ME
                obj.Quality=struct('available',false,'message',['Quality screening unavailable: ' ME.message]);
                obj.appendLog(obj.Quality.message);
            end
            obj.IsRunning=false;obj.Status=previousStatus;obj.StatusDetail=previousDetail;
            obj.RunProgress=previousProgress;obj.sendState();
        end

        function previewCskBaselines(obj, payload)
            %PREVIEWCSKBASELINES Baselines, coherence ranking and weather of a CSK stack.
            %   Helps the user choose a manual master before the run.
            % Baselines, expected-coherence ranking and weather of the
            % current CSK stack, before choosing a manual master.
            if obj.IsRunning, return; end
            cfg = obj.configFromPayload(payload);
            if ~strcmp(cfg.constellation,'CSK'), return; end
            folder = phase_preprocessing.dataFolder(obj.ProjectDir);
            previousStatus = obj.Status; previousDetail = obj.StatusDetail;
            obj.IsRunning = true; obj.Status = 'running';
            obj.StatusDetail = 'Computing COSMO-SkyMed baselines'; obj.sendState();
            restore = onCleanup(@() obj.finishPreview(previousStatus, previousDetail)); %#ok<NASGU>
            obj.appendLog('Computing COSMO-SkyMed baselines from the orbit state vectors...');
            result = phase_preprocessing.cskBaselines(folder, ...
                [cfg.lon_min cfg.lon_max cfg.lat_min cfg.lat_max], @(message) obj.appendLog(message));
            if ~result.available
                obj.appendLog(['Baselines unavailable: ' result.message]);
                return
            end
            obj.appendLog('Screening rain and snow for the best-ranked acquisitions (Open-Meteo archive)...');
            script = fullfile(obj.RootDir,'python','snap2stamps','bin','phase_csk_weather.py');
            [status, output] = obj.runPython(script, {'--selection', ...
                fullfile(folder,'csk_master_selection.json'), '--master', char(cfg.master_date)});
            if status ~= 0
                obj.appendLog(['Weather screening unavailable: ' strtrim(output)]);
            elseif ~isempty(strtrim(output))
                obj.appendLog(strtrim(output));
            end
        end

        function finishPreview(obj, status, detail)
            %FINISHPREVIEW Restore the status saved before the baseline preview.
            obj.IsRunning = false; obj.Status = status; obj.StatusDetail = detail;
            obj.sendState();
        end

        %% Interface state and helpers
        function sendState(obj)
            %SENDSTATE Send the complete state to the page.
            if isempty(obj.HTML) || ~isvalid(obj.HTML), return; end
            if ~obj.IsRunning
                rankingFile = fullfile(phase_preprocessing.dataFolder(obj.ProjectDir),'csk_master_selection.json');
                if isfile(rankingFile), obj.CskMaster = fileread(rankingFile); else, obj.CskMaster = ''; end
            end
            qualityState=obj.Quality;
            if obj.IsRunning
                qualityState=struct('available',false,'message','Quality screening is available after preprocessing completes.');
            elseif isfield(obj.Quality,'available') && obj.Quality.available
                obj.Quality=phase_project.readPsiQuality(phase_preprocessing.qualityExportFolder(obj.ProjectDir,obj.SavedConfig));
                qualityState=obj.Quality;
            end
            mapState = struct('coastlines',{obj.MapBase}, ...
                'footprints',{obj.MapFootprints},'polygon',obj.MapPolygon);
            updateState = struct('context',obj.UpdateContext, ...
                'results',{obj.UpdateResults},'status',obj.UpdateStatus,'busy',obj.UpdateBusy,'stack',obj.Stack);
            state = struct('kind','state','version',phase_project.displayVersion(obj.RootDir), ...
                'workDir',phase_preprocessing.dataFolder(obj.ProjectDir), ...
                'configPath',fullfile(phase_preprocessing.dataFolder(obj.ProjectDir),'input_preprocessing.mat'), ...
                'schema',phase_preprocessing.schema(), ...
                'config',phase_preprocessing.configToUi(obj.Config), ...
                'detectedFields',{{}},'dirty',obj.IsDirty,'running',obj.IsRunning, ...
                'embedded',~obj.OwnsFigure,'status',obj.Status,'statusDetail',obj.StatusDetail,'logs',{obj.Logs}, ...
                'runProgress',obj.RunProgress, ...
                'map',mapState,'slaves',{obj.SlaveFiles}, ...
                'quality',qualityState,'cskMaster',obj.CskMaster, ...
                'downloader',obj.Downloader,'update',updateState, ...
                'transfer',obj.Transfer,'tracks',obj.trackState());
            obj.HTML.Data = state; drawnow limitrate
        end

        function showError(obj, titleText, message)
            %SHOWERROR Show an error dialog, or a warning if no figure is available.
            try, uialert(obj.UIFigure, char(string(message)), titleText);
            catch, warning('%s: %s', titleText, char(string(message))); end
        end

        function [status, output] = runPython(obj, scriptPath, arguments)
            %RUNPYTHON Run a Python script with the configured interpreter.
            %   Scripts of the downloadasf folder receive the project ASF folder in
            %   the PHASE_ASF_DATA_DIR environment variable.
            pythonExecutable = phase_preprocessing.resolvePython(obj.Config.python);
            parts = [{pythonExecutable},{scriptPath},arguments];
            quoted = cellfun(@quoteCommandArgument,parts,'UniformOutput',false);
            command = strjoin(quoted,' ');
            if strcmp(fileparts(scriptPath),fullfile(obj.RootDir,'python','downloadasf'))
                asfFolder = fullfile(obj.ProjectDir,'downloadasf');
                if ~isfolder(asfFolder), mkdir(asfFolder); end
                previous = getenv('PHASE_ASF_DATA_DIR');
                cleanup = onCleanup(@() setenv('PHASE_ASF_DATA_DIR',previous)); %#ok<NASGU>
                setenv('PHASE_ASF_DATA_DIR',asfFolder);
            end
            [status,output] = system(command);
        end
    end
end

%% Local helpers: general
function pos = centeredPosition(width, height)
%CENTEREDPOSITION Figure position of WIDTHxHEIGHT centred on the screen.
screen = get(groot, 'ScreenSize');
width = min(width, max(1050, screen(3)-60)); height = min(height, max(720, screen(4)-100));
pos = [max(20,(screen(3)-width)/2), max(40,(screen(4)-height)/2), width, height];
end

function label = constellationLabel(cfg)
%CONSTELLATIONLABEL Display name of the constellation in CFG.
if strcmp(cfg.constellation, 'CSK'), label = 'COSMO-SkyMed'; else, label = 'Sentinel-1'; end
end

function out = ternary(condition, yesValue, noValue)
%TERNARY Return YESVALUE if CONDITION is true, otherwise NOVALUE.
if condition, out = yesValue; else, out = noValue; end
end

function openFolder(pathValue)
%OPENFOLDER Open a folder in the system file browser.
if ispc, winopen(pathValue);
else, desktop = java.awt.Desktop.getDesktop(); desktop.open(java.io.File(pathValue)); end
end

function closeProgress(dialog)
%CLOSEPROGRESS Close a progress dialog, ignoring errors.
try, if ~isempty(dialog) && isvalid(dialog), close(dialog); end, catch, end
end

function value = quoteCommandArgument(raw)
%QUOTECOMMANDARGUMENT Quote a command-line argument with double quotes.
value = char(string(raw)); value = strrep(value,'"','""'); value = ['"' value '"'];
end

function writeJson(pathValue, value)
%WRITEJSON Write VALUE as indented JSON, creating the folder.
folder = fileparts(pathValue); if ~isfolder(folder), mkdir(folder); end
fid = fopen(pathValue,'w');
if fid==-1, error('PHASE:CannotWriteJSON','Cannot write %s.',pathValue); end
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',jsonencode(value,'PrettyPrint',true));
end

function deleteIfExists(pathValue)
%DELETEIFEXISTS Delete a file if it exists.
if isfile(pathValue), delete(pathValue); end
end

function cleanupFiles(paths)
%CLEANUPFILES Delete the given files if they exist.
for k = 1:numel(paths), deleteIfExists(paths{k}); end
end

function removeQualityTemporary(folder)
%REMOVEQUALITYTEMPORARY Delete the temporary quality folder.
if isfolder(folder)
    try,rmdir(folder,'s');catch,end
end
end

%% Local helpers: map
function polygon = bboxPolygon(cfg)
%BBOXPOLYGON Closed polygon of the bounding box in CFG.
polygon = [cfg.lon_min cfg.lat_min; cfg.lon_max cfg.lat_min; ...
    cfg.lon_max cfg.lat_max; cfg.lon_min cfg.lat_max; cfg.lon_min cfg.lat_min];
end

function value = numericMatrix(raw)
%NUMERICMATRIX Convert a JSON-decoded coordinate list to an N-by-2 matrix.
if iscell(raw)
    try
        if isvector(raw) && all(cellfun(@(row) isnumeric(row) && numel(row) == 2, raw))
            value = vertcat(raw{:});
        else
            value = cell2mat(raw);
        end
    catch
        value = zeros(0, 2);
    end
else
    value = double(raw);
end
value = squeeze(value);
if size(value, 2) ~= 2 && size(value, 1) == 2, value = value.'; end
end

function changed = bboxChanged(left, right)
%BBOXCHANGED True if the AOI bounds differ between two configurations.
fields = {'lon_min','lon_max','lat_min','lat_max'};
changed = any(cellfun(@(name) ~isequaln(left.(name), right.(name)), fields));
end

function keys = successfulTileKeys(result)
%SUCCESSFULTILEKEYS Keys of the tiles downloaded by the tile cache script.
keys = {};
if ~isstruct(result) || ~isfield(result,'successful') || isempty(result.successful)
    return;
end
successful = result.successful;
if isstruct(successful) && isfield(successful,'key')
    keys = cellstr(string({successful.key}));
end
end

%% Local helpers: ASF search
function filters = normalizeFilters(raw, filters)
%NORMALIZEFILTERS Merge the filters sent by the page into FILTERS.
multiFields = {'processingLevel','beamMode','polarization','flightDirection','subtype'};
for k = 1:numel(multiFields)
    name = multiFields{k};
    if isfield(raw,name), filters.(name) = asCellText(raw.(name)); end
end
textFields = {'dataset','startDate','endDate','pathStart','pathEnd', ...
    'frameStart','frameEnd','groupID','samplingRate','samplingUnit'};
for k = 1:numel(textFields)
    name = textFields{k};
    if isfield(raw,name), filters.(name) = char(string(raw.(name))); end
end
filters.dataset = 'SENTINEL-1';
end

function request = buildSearchRequest(filters, polygon)
%BUILDSEARCHREQUEST ASF search request for FILTERS and the AOI POLYGON.
%   Empty or zero values are left out of the request.
request = struct();
request.repository = 'ASF'; request.dataset = 'SENTINEL-1';
request.processingLevel = filters.processingLevel;
request.beamMode = filters.beamMode;
request.polarization = filters.polarization;
request.flightDirection = filters.flightDirection;
request.subtype = filters.subtype;
request.startDate = optionalText(filters.startDate);
request.endDate = optionalText(filters.endDate);
request.pathStart = optionalNumber(filters.pathStart);
request.pathEnd = optionalNumber(filters.pathEnd);
request.frameStart = optionalNumber(filters.frameStart);
request.frameEnd = optionalNumber(filters.frameEnd);
request.groupID = optionalNumber(filters.groupID);
request.sampling = struct('rate',optionalNumber(filters.samplingRate),'unit',[]);
if ~isempty(request.sampling.rate), request.sampling.unit = char(string(filters.samplingUnit)); end
corners = polygon;
if size(corners,1)>1 && isequal(corners(1,:),corners(end,:)), corners(end,:) = []; end
request.aoi = struct('type','polygon','corners',corners);
end

function value = optionalText(raw)
%OPTIONALTEXT Trimmed text, or [] if empty.
value = strtrim(char(string(raw)));
if isempty(value), value = []; end
end

function value = optionalNumber(raw)
%OPTIONALNUMBER Finite non-zero number, or [] otherwise.
if isnumeric(raw) && isscalar(raw), value = double(raw); else, value = str2double(strtrim(char(string(raw)))); end
if isempty(value) || ~isscalar(value) || ~isfinite(value) || value==0, value = []; end
end

function values = asCellText(raw)
%ASCELLTEXT Non-empty values of RAW as a cell array of char.
if isempty(raw), values = {}; return; end
if iscell(raw), values = cellfun(@(item) char(string(item)),raw,'UniformOutput',false);
else, values = cellstr(string(raw)); end
values = values(~cellfun(@isempty,values));
end

function backupAsfFiles(rootDir)
%BACKUPASFFILES Keep a copy of the complete search results (*_all.json).
folder = fullfile(rootDir,'downloadasf');
pairs = {'download_data.json','download_data_all.json'; ...
    'search_summary.json','search_summary_all.json'};
for k = 1:size(pairs,1)
    source = fullfile(folder,pairs{k,1}); target = fullfile(folder,pairs{k,2});
    if isfile(source), copyfile(source,target,'f'); end
end
end

function names = payloadNames(payload)
%PAYLOADNAMES Scene names selected in the page.
if ~isstruct(payload) || ~isfield(payload,'sceneNames'), names = strings(0,1); return; end
names = string(payload.sceneNames); names = names(strlength(names)>0);
end

function validateCompatibleSelection(products)
%VALIDATECOMPATIBLESELECTION Require one path, frame and direction.
if isempty(products), error('PHASE:NoASFSelection','Select at least one ASF result.'); end
paths = unique([products.pathNumber]); frames = unique([products.frameNumber]);
directions = unique(string({products.direction}));
if numel(paths)>1 || numel(frames)>1 || numel(directions)>1
    error('PHASE:IncompatibleASFSelection', ...
        'Selected products must share one path, frame and direction. Paths: %s; frames: %s; directions: %s.', ...
        mat2str(paths),mat2str(frames),strjoin(directions,', '));
end
end

function count = countExisting(folder, products)
%COUNTEXISTING Number of PRODUCTS already downloaded in FOLDER.
count = 0;
for k = 1:numel(products)
    if isfile(fullfile(folder,[products(k).sceneName '.zip'])), count = count+1; end
end
end

function saveAsfSelection(rootDir, products)
%SAVEASFSELECTION Restrict the ASF result files to the selected products.
%   Also records the request used for the download.
folder = fullfile(rootDir,'downloadasf');
downloadPath = fullfile(folder,'download_data_all.json');
summaryPath = fullfile(folder,'search_summary_all.json');
if ~isfile(downloadPath) || ~isfile(summaryPath)
    error('PHASE:MissingASFSearchFiles','Run an ASF search before downloading.');
end
names = string({products.sceneName});
download = jsondecode(fileread(downloadPath));
information = download.information;
selectedInfo = information(ismember(string({information.sceneName}),names));
output = struct(); output.information = selectedInfo;
writeJson(fullfile(folder,'download_data.json'),output);

summary = jsondecode(fileread(summaryPath));
allProducts = summary.products;
selectedProducts = allProducts(ismember(string({allProducts.sceneName}),names));
summary.products = selectedProducts;
summary.product_count = numel(selectedProducts);
summary.total_size_gb = round(sum([selectedProducts.size]),2);
summary.total_size_bytes = sum([selectedProducts.size_bytes]);
writeJson(fullfile(folder,'search_summary.json'),summary);

requestPath = fullfile(folder,'search_request.json');
if isfile(requestPath)
    request = jsondecode(fileread(requestPath));
    request.pathStart = products(1).pathNumber; request.pathEnd = products(1).pathNumber;
    request.frameStart = products(1).frameNumber; request.frameEnd = products(1).frameNumber;
    request.flightDirection = {products(1).direction};
    writeJson(fullfile(folder,'last_download_request.json'),request);
end
end

%% Local helpers: downloads
function state = defaultTransfer()
%DEFAULTTRANSFER State of the download panel when nothing is running.
state = struct( ...
    'active',false,'canStop',false,'kind','','phase','idle', ...
    'percentage',0,'currentIndex',0,'totalFiles',0,'currentFile','', ...
    'currentBytes',0,'currentTotalBytes',0,'completedBytes',0, ...
    'expectedTotalBytes',0,'completedFiles',0,'downloadedFiles',0, ...
    'skippedFiles',0,'failedFiles',0,'message','No image download is running.');
end

function state = mergeTransferProgress(state, progress)
%MERGETRANSFERPROGRESS Copy the fields read from progress.json into STATE.
fields = {'kind','phase','percentage','currentIndex','totalFiles', ...
    'currentFile','currentBytes','currentTotalBytes','completedBytes', ...
    'expectedTotalBytes','completedFiles','skippedFiles','failedFiles','message'};
for k = 1:numel(fields)
    name = fields{k};
    if isfield(progress,name), state.(name) = progress.(name); end
end
state.canStop = true;
end

function entries = initialDownloadEntries(rootDir, selected)
%INITIALDOWNLOADENTRIES Download entries (name, url, size) of ASF products.
pathValue = fullfile(rootDir,'downloadasf','download_data.json');
if ~isfile(pathValue)
    error('PHASE:MissingASFDownloadData', ...
        'The selected ASF download metadata file was not created.');
end
data = jsondecode(fileread(pathValue));
if ~isfield(data,'information') || isempty(data.information)
    error('PHASE:MissingASFDownloadData','The ASF download metadata contains no URLs.');
end
information = data.information;
template = struct('name','','url','','sizeBytes',0);
entries = repmat(template,0,1);
for k = 1:numel(selected)
    scene = char(string(selected(k).sceneName));
    match = find(strcmp(string({information.sceneName}),string(scene)),1);
    if isempty(match) || ~isfield(information(match),'url'), continue; end
    entry = template;
    entry.name = [scene '.zip'];
    entry.url = char(string(information(match).url));
    entry.sizeBytes = double(selected(k).sizeBytes);
    entries(end+1,1) = entry; %#ok<AGROW>
end
if numel(entries) ~= numel(selected)
    error('PHASE:MissingASFDownloadURL', ...
        'One or more selected ASF products have no download URL.');
end
end

function entries = updateDownloadEntries(selected)
%UPDATEDOWNLOADENTRIES Download entries of update acquisitions.
template = struct('name','','url','','sizeBytes',0);
entries = repmat(template,numel(selected),1);
for k = 1:numel(selected)
    entries(k).name = [char(string(selected(k).sceneName)) '.zip'];
    entries(k).url = char(string(selected(k).url));
    if isfield(selected,'sizeBytes')
        entries(k).sizeBytes = double(selected(k).sizeBytes);
    end
end
end

function results = normalizeUpdateResults(raw)
%NORMALIZEUPDATERESULTS Update search results with all fields present.
template = struct('sceneName','','date','','startTime','','platform','', ...
    'polarization','','pathNumber',0,'frameNumber',0, ...
    'url','','sizeBytes',0,'selected',true);
if isempty(raw), results = repmat(template,0,1); return; end
results = repmat(template,numel(raw),1);
for k = 1:numel(raw)
    fields = {'sceneName','date','startTime','platform','polarization','url'};
    for j = 1:numel(fields)
        name = fields{j};
        if isfield(raw(k),name), results(k).(name) = char(string(raw(k).(name))); end
    end
    if isfield(raw(k),'pathNumber'), results(k).pathNumber = double(raw(k).pathNumber); end
    if isfield(raw(k),'frameNumber'), results(k).frameNumber = double(raw(k).frameNumber); end
    if isfield(raw(k),'sizeBytes'), results(k).sizeBytes = double(raw(k).sizeBytes); end
    results(k).selected = true;
end
end

function cleanupTransferDirectory(pathValue)
%CLEANUPTRANSFERDIRECTORY Delete the transfer control folder.
if isempty(pathValue) || ~isfolder(pathValue), return; end
try, rmdir(pathValue,'s'); catch, end
end

function value = fieldOr(data, field, fallback)
%FIELDOR DATA.(FIELD) when DATA is a struct holding it, otherwise FALLBACK.
value = fallback;
if isstruct(data) && isfield(data,field) && ~isempty(data.(field))
    value = data.(field);
end
end
