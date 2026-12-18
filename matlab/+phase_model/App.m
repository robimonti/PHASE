classdef App < handle
    %APP Controller of the Displacement Modeling user interface.
    %   APP = phase_model.App() opens the Modeling module in its own
    %   window, using the installation folder for configuration and outputs.
    %   APP = phase_model.App(ROOTDIR, PROJECTDIR) works on the PHASE
    %   project PROJECTDIR with the code installed in ROOTDIR.
    %   APP = phase_model.App(ROOTDIR, PROJECTDIR, PARENT) embeds the
    %   interface in the container PARENT (used by the PHASE hub).
    %
    %   The interface is an HTML page (ui/model) shown in a
    %   uihtml component. The page sends events (save, start, browse, map
    %   edits, ...) handled by onHtmlEvent; this class answers by pushing
    %   the full state (sendState) or a light status update (sendStatus).
    %   The numerical work is done by phase_model.ProcessingEngine.
    %
    %   The configuration is stored as input_model.mat in the project and
    %   must be saved before a run can start.
    %
    %   See also phase_model.ProcessingEngine, phase_hub.App.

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
        HTML                    % uihtml component with the Model page
        HostContainer           % Container the interface is placed in
        ContentGrid             % 1x1 grid holding HTML inside the container
        OwnsFigure = true       % False when embedded in the hub

        % --- Engine, folders and configuration ---------------------------
        Engine                  % phase_model.ProcessingEngine
        RootDir                 % Installation folder (code)
        ProjectDir              % Project folder (data), or RootDir
        UiDir                   % Writable copy of the HTML interface
        Config                  % Configuration shown in the interface
        InputSource = ''        % Dataset which supplied the automatic input
        InputDate = NaT         % Export day zero, NaT for a legacy file
        SavedConfig             % Configuration last saved to disk

        % --- Run state and logs ------------------------------------------
        Logs = {}               % Recent log entries (time, message)
        Status = 'idle'         % idle | saved | running | success | stopped | error
        StatusDetail = 'Initialising PHASE Model' % Text shown next to the status
        IsDirty = false         % Visible configuration differs from saved one
        IsRunning = false       % A modelling run is in progress
        StopRequested = false   % The user pressed Stop during the run
        RunStartedAt = []       % Start time of the current run
        Progress = struct('percentage',0,'phase','Ready', ...
            'elapsedSeconds',0)
        LiveLogFile = ''        % Command-window diary of the current run
        LiveLogUrl = ''         % Same file, relative to the HTML page
        DiaryActive = false     % The diary is recording
        Results = struct('title',{},'file',{},'url',{},'path',{}) % Figures of the last run
        ResultsDir = ''         % Output folder of the last successful run

        % --- Map ------------------------------------------------------------
        MapBase                 % Coastline vectors for the map background
        MapPolygon              % AOI polygon (lon, lat), closed
        MapPsExtent = zeros(0,2) % Bounding box of the PS in the input file
        MapAoiFootprints = struct([]) % Parts of the AOI shapefile
        MapTileBusy = false     % A satellite-tile download is in progress
        CombinePageOpened = false
        CombineCatalog = struct('folder',{},'modified',{},'model',{},'reason',{})
        CombineSettings = phase_combine.defaultOptions()
        CombineModels = {}      % Model results chosen for the geometry combination
        CombineOutput = ''      % Folder of the last geometry combination
        CombineAllowReference = false % User accepted different reference areas
    end

    methods
        function obj = App(rootDir,projectDir,parent)
            %APP Load the configuration, build the interface and create the engine.
            %   Engine creation errors are shown in the interface instead of
            %   aborting, so the user can fix the configuration.
            if nargin < 1 || isempty(rootDir)
                rootDir = phase_model.projectRoot();
            end
            obj.RootDir = char(java.io.File(rootDir).getCanonicalPath());
            obj.UiDir = phase_project.uiRuntime( ...
                fullfile(obj.RootDir,'ui','model'),'model');
            if nargin < 2 || isempty(projectDir)
                obj.ProjectDir = obj.RootDir;
            else
                [~,projectPaths] = phase_project.open(projectDir);
                obj.ProjectDir = projectPaths.root;
            end
            [obj.Config,info] = phase_model.loadConfig(obj.ProjectDir);
            obj.SavedConfig = obj.Config;
            [latest,obj.InputSource] = phase_model.projectInput(obj.ProjectDir);
            if ~isempty(latest)
                obj.Config.filepathIN = latest;
            elseif ~isempty(phase_preprocessing.activeTrack(obj.ProjectDir)) && ...
                    startsWith(obj.Config.filepathIN,[obj.ProjectDir filesep])
                % A new track may not have published a series yet.
                obj.Config.filepathIN = '';
            end
            obj.refreshInputDate();
            obj.IsDirty = ~info.exists || ~phase_model.configsEqual(obj.Config,obj.SavedConfig);
            obj.MapBase = phase_model.mapBase();
            obj.MapPolygon = configPolygon(obj.Config);
            obj.applyDefaultPsBounds();
            obj.refreshMapAoi(false);

            if nargin >= 3 && ~isempty(parent)
                obj.OwnsFigure = false;
                obj.HostContainer = parent;
                obj.UIFigure = ancestor(parent,'figure');
            else
                obj.UIFigure = uifigure( ...
                    'Name','PHASE · Geospatial Model', ...
                    'Color',[1 1 1], ...
                    'Position',centeredPosition(1500,920));
                obj.UIFigure.UserData = obj;
                obj.UIFigure.CloseRequestFcn = @(~,~) delete(obj);
                obj.HostContainer = obj.UIFigure;
            end
            grid = uigridlayout(obj.HostContainer,[1 1]);
            obj.ContentGrid = grid;
            grid.Padding = [0 0 0 0];
            uiPath = fullfile(obj.UiDir,'index.html');
            obj.HTML = uihtml(grid,'HTMLSource',uiPath);
            obj.HTML.HTMLEventReceivedFcn = @(~,event) obj.onHtmlEvent(event);
            drawnow;
            obj.sendState();

            try
                obj.appendLog('Initialising the native PHASE Model engine…');
                outputRoot = '';
                if ~strcmp(obj.ProjectDir,obj.RootDir)
                    projectPaths = phase_project.paths(obj.ProjectDir);
                    outputRoot = projectPaths.model;
                end
                obj.Engine = phase_model.ProcessingEngine( ...
                    obj.Config,obj.ProjectDir,outputRoot);
                obj.Engine.ExternalLogCallback = @(message) obj.appendLog(message);
                obj.Engine.ExternalProgressCallback = @(progress) obj.onProgress(progress);
                phase_model.applyConfigToEngine(obj.Engine,obj.Config);
                if info.exists && ~obj.IsDirty
                    obj.Status = 'saved';
                    obj.StatusDetail = 'Configuration loaded; model ready';
                    obj.appendLog(['Loaded configuration: ' info.path]);
                elseif info.exists
                    obj.Status = 'idle';
                    obj.StatusDetail = 'Default PS extent detected; Start will save it';
                    obj.appendLog(['Loaded configuration and initialised its missing AOI: ' ...
                        info.path]);
                else
                    obj.Status = 'idle';
                    obj.StatusDetail = 'Review the initial configuration; Start will save it';
                    obj.appendLog('No input_model.mat exists yet; initial defaults loaded.');
                end
                obj.appendLog('PHASE Model engine ready.');
            catch ME
                obj.Status = 'error';
                obj.StatusDetail = ME.message;
                obj.appendLog(['Engine initialisation failed [' ME.identifier ']: ' ME.message]);
                obj.showError('PHASE Model',ME.message);
            end
            obj.sendState();
        end

        function refreshProjectInput(obj,trackChanged)
            % Refresh the selected track without resetting shared model settings.
            if nargin < 2, trackChanged = false; end
            [file,source] = phase_model.projectInput(obj.ProjectDir);
            if ~trackChanged && (isempty(file) || (isempty(obj.InputSource) && ...
                    ~isempty(obj.Config.filepathIN)))
                return
            end
            if trackChanged
                obj.Logs = {};
                obj.Status = 'idle';
                obj.StatusDetail = 'Review the model input for the active track';
                obj.RunStartedAt = [];
                obj.Progress = struct('percentage',0,'phase','Ready','elapsedSeconds',0);
                obj.LiveLogUrl = '';
                obj.LiveLogFile = '';
                obj.Results = obj.Results([]);
                obj.ResultsDir = '';
            end
            obj.Config.filepathIN = file;
            obj.InputSource = source;
            obj.refreshInputDate();
            obj.applyDefaultPsBounds();
            obj.refreshMapAoi(false);
            obj.IsDirty = ~phase_model.configsEqual(obj.Config,obj.SavedConfig);
            obj.sendState();
        end

        function appendLog(obj,message)
            %APPENDLOG Add a timestamped line to the log panel (last 800 kept).
            message = char(string(message));
            if isempty(strtrim(message)), return; end
            entry = struct( ...
                'time',char(datetime('now','Format','HH:mm:ss')), ...
                'message',message);
            obj.Logs{end+1} = entry;
            if numel(obj.Logs) > 800
                obj.Logs = obj.Logs(end-799:end);
            end
            try
                if ~isempty(obj.HTML) && isvalid(obj.HTML)
                    sendEventToHTMLSource(obj.HTML,'PhaseLog',entry);
                    drawnow limitrate
                end
            catch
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
            %DELETE Stop the diary, delete the engine and remove the interface.
            obj.endDiary();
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

        function onHtmlEvent(obj,event)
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
                    case 'ready'
                        obj.sendState();
                        obj.markPageReady();
                    case 'changed'
                        obj.updateFromPayload(payload);
                    case 'load'
                        obj.loadFromDisk();
                    case 'save'
                        obj.saveFromPayload(payload);
                    case 'start'
                        obj.startFromPayload(payload);
                    case 'stop'
                        obj.requestHardStop();
                    case 'browse'
                        obj.browseFromPayload(payload);
                    case 'estimatepsbounds'
                        obj.estimatePsBoundsFromPayload(payload);
                    case 'importaoigrid'
                        obj.importAoiGridFromPayload(payload);
                    case {'combineadd','combineremove','combinerun','combineopen','combinereference','combinelookside','combinesettings','combinerefresh'}
                        obj.combineAction(name,payload);
                    case 'previewcustommodel'
                        obj.updateFromPayload(payload);
                        phase_model_custom.preview(obj.Config);
                    case 'mapaoichanged'
                        obj.mapAoiChanged(payload);
                    case 'maptilesrequested'
                        obj.cacheMapTiles(payload);
                    case 'openroot'
                        openFolder(obj.ProjectDir);
                    case 'openresult'
                        obj.openResult(payload);
                    case 'clearlog'
                        obj.Logs = {};
                        obj.sendState();
                    otherwise
                        obj.appendLog(['Unknown interface event: ' name]);
                end
            catch ME
                if ~obj.IsRunning
                    obj.Status = 'error';
                    obj.StatusDetail = ME.message;
                end
                obj.appendLog(['Interface action failed [' ME.identifier ']: ' ME.message]);
                obj.showError('PHASE Model',ME.message);
                obj.sendState();
            end
        end

        function config = payloadConfig(obj,payload)
            %PAYLOADCONFIG Convert the configuration sent by the page to MATLAB types.
            if isstruct(payload) && isfield(payload,'config')
                payload = payload.config;
            end
            if ~isstruct(payload)
                error('PHASE_Model:missingConfig', ...
                    'The interface did not send a configuration.');
            end
            config = phase_model.uiToConfig(payload);
            if ~isnat(obj.InputDate) && strcmp(config.filepathIN,obj.Config.filepathIN)
                config.t0IN = obj.InputDate;
            end
        end

        %% Configuration
        function refreshInputDate(obj)
            obj.InputDate = phase_model.exportDate(obj.Config.filepathIN);
            if ~isnat(obj.InputDate), obj.Config.t0IN = obj.InputDate; end
        end

        function updateFromPayload(obj,payload)
            %UPDATEFROMPAYLOAD Accept edits from the page without saving them.
            %   A new input refreshes the PS extent and preserves the shared AOI.
            candidate = obj.payloadConfig(payload);
            inputChanged = ~strcmp(char(string(candidate.filepathIN)), ...
                char(string(obj.Config.filepathIN)));
            obj.Config = candidate;
            if inputChanged
                obj.InputSource = '';
                obj.refreshInputDate();
                obj.applyDefaultPsBounds();
            end
            obj.refreshMapAoi(false);
            obj.IsDirty = ~phase_model.configsEqual(obj.Config,obj.SavedConfig);
            if ~obj.IsRunning
                obj.Status = ternary(obj.IsDirty,'idle','saved');
                obj.StatusDetail = ternary(obj.IsDirty, ...
                    'Unsaved changes','Configuration saved and ready');
            end
            obj.sendState();
        end

        function saveFromPayload(obj,payload)
            %SAVEFROMPAYLOAD Validate and save the configuration to input_model.mat.
            if obj.IsRunning, return; end
            candidate = obj.payloadConfig(payload);
            [errors,warnings] = phase_model.validateConfig(candidate,false);
            if ~isempty(errors)
                error('PHASE_Model:invalidConfiguration','%s',strjoin(errors,newline));
            end
            [pathValue,candidate] = phase_model.saveConfig(obj.ProjectDir,candidate);
            obj.Config = candidate;
            obj.SavedConfig = candidate;
            obj.refreshMapAoi(true);
            obj.IsDirty = false;
            phase_model.applyConfigToEngine(obj.Engine,candidate);
            obj.Status = 'saved';
            obj.StatusDetail = 'Configuration saved and ready';
            obj.appendLog(['Saved configuration: ' pathValue]);
            for k = 1:numel(warnings), obj.appendLog(['NOTICE: ' warnings{k}]); end
            obj.sendState();
        end

        function loadFromDisk(obj)
            %LOADFROMDISK Reload the saved configuration, discarding unsaved edits.
            if obj.IsRunning, return; end
            [candidate,info] = phase_model.loadConfig(obj.ProjectDir);
            if ~info.exists
                error('PHASE_Model:configMissing', ...
                    'No input_model.mat exists yet. Review the settings and press Save.');
            end
            obj.Config = candidate;
            obj.SavedConfig = candidate;
            obj.InputSource = '';
            obj.refreshInputDate();
            obj.MapPolygon = configPolygon(candidate);
            obj.IsDirty = ~phase_model.configsEqual(obj.Config,obj.SavedConfig);
            obj.applyDefaultPsBounds();
            obj.refreshMapAoi(true);
            phase_model.applyConfigToEngine(obj.Engine,obj.Config);
            obj.Status = ternary(obj.IsDirty,'idle','saved');
            obj.StatusDetail = ternary(obj.IsDirty, ...
                'Default PS extent detected; Start will save it', ...
                'Configuration loaded');
            obj.appendLog(['Loaded configuration: ' info.path]);
            obj.sendState();
        end

        function browseFromPayload(obj,payload)
            %BROWSEFROMPAYLOAD Open a file/folder dialog for one configuration field.
            %   Supported fields: filepathIN, pythonPath, filepathAOI, filepath_EXTR,
            %   customFunctionFile and coherence_dir.
            if obj.IsRunning, return; end
            if isstruct(payload) && isfield(payload,'config')
                obj.updateFromPayload(payload.config);
            end
            fieldName = char(string(payload.field));
            selected = '';
            switch fieldName
                case 'filepathIN'
                    startFolder = obj.ProjectDir;
                    if ~strcmp(obj.ProjectDir,obj.RootDir)
                        projectPaths = phase_project.paths(obj.ProjectDir);
                        startFolder = projectPaths.exports;
                    end
                    [file,path] = uigetfile({'*.xlsx;*.csv','Time-series files (*.xlsx, *.csv)'}, ...
                        'Select displacement time series',startFolder);
                    if ~isequal(file,0), selected = fullfile(path,file); end
                case 'pythonPath'
                    [file,path] = uigetfile({'*','Python executable'}, ...
                        'Select Python executable');
                    if ~isequal(file,0), selected = fullfile(path,file); end
                case 'filepathAOI'
                    [file,path] = uigetfile({'*.shp','Shapefile (*.shp)'}, ...
                        'Select AOI shapefile',obj.ProjectDir);
                    if ~isequal(file,0), selected = fullfile(path,file); end
                case 'filepath_EXTR'
                    [file,path] = uigetfile({'*.txt;*.csv','Query-point files (*.txt, *.csv)'}, ...
                        'Select query-points file',obj.ProjectDir);
                    if ~isequal(file,0), selected = fullfile(path,file); end
                case 'customFunctionFile'
                    [file,path] = uigetfile({'*.m','MATLAB model function (*.m)'}, ...
                        'Select custom deterministic model',obj.ProjectDir);
                    if ~isequal(file,0), selected = fullfile(path,file); end
                case 'coherence_dir'
                    value = uigetdir(obj.ProjectDir,'Select coherence folder');
                    if ~isequal(value,0), selected = value; end
                otherwise
                    error('PHASE_Model:invalidBrowseField', ...
                        'Unsupported browse field: %s',fieldName);
            end
            if isempty(selected), return; end
            obj.Config.(fieldName) = selected;
            if strcmp(fieldName,'filepathIN')
                obj.InputSource = '';
                obj.refreshInputDate();
                obj.applyDefaultPsBounds();
            elseif strcmp(fieldName,'filepathAOI')
                obj.Config.flag_AOIbb = false;
            end
            obj.refreshMapAoi(true);
            obj.IsDirty = ~phase_model.configsEqual(obj.Config,obj.SavedConfig);
            obj.Status = 'idle';
            obj.StatusDetail = 'Unsaved changes';
            obj.sendState();
        end

        %% Processing run
        function startFromPayload(obj,payload)
            %STARTFROMPAYLOAD Save the visible configuration if needed, then run.
            %   The visible configuration must be valid; unsaved changes (or a
            %   configuration never saved) are written to input_model.mat first,
            %   as in the StaMPS module. The run is synchronous; its output is recorded in a diary that
            %   the page shows live and that is copied to the project log folder.
            if obj.IsRunning, return; end
            candidate = obj.payloadConfig(payload);
            [errors,warnings] = phase_model.validateConfig(candidate,true);
            if ~isempty(errors)
                error('PHASE_Model:invalidConfiguration','%s',strjoin(errors,newline));
            end
            savedPath = '';
            if obj.IsDirty || ~phase_model.configsEqual(candidate,obj.SavedConfig)
                [savedPath,candidate] = phase_model.saveConfig(obj.ProjectDir,candidate);
                obj.SavedConfig = candidate;
            end
            obj.Config = candidate;
            if ~isempty(savedPath), obj.refreshMapAoi(false); end
            obj.IsDirty = false;
            obj.IsRunning = true;
            obj.Results = struct('title',{},'file',{},'url',{},'path',{});
            obj.ResultsDir = '';
            obj.StopRequested = false;
            obj.Engine.StopRequested = false;
            obj.Status = 'running';
            obj.StatusDetail = 'Preparing environment';
            obj.RunStartedAt = datetime('now');
            obj.Progress = struct('percentage',0,'phase','Preparing environment', ...
                'elapsedSeconds',0);
            obj.beginDiary();
            if ~isempty(savedPath)
                obj.appendLog(['Saved configuration before Start: ' savedPath]);
            end
            obj.appendLog('Starting PHASE geospatial modelling.');
            for k = 1:numel(warnings), obj.appendLog(['NOTICE: ' warnings{k}]); end
            obj.sendState();
            try
                phase_model.applyConfigToEngine(obj.Engine,candidate);
                obj.Engine.run();
                obj.IsRunning = false;
                obj.Status = 'success';
                if isempty(obj.Engine.outputDir)
                    obj.StatusDetail = 'Processing completed';
                else
                    obj.StatusDetail = ['Completed: ' obj.Engine.outputDir];
                end
                obj.Progress.percentage = 100;
                obj.Progress.phase = 'Processing complete';
                obj.ResultsDir = char(string(obj.Engine.outputDir));
                try
                    obj.Results = phase_model.resultPreviews(obj.ResultsDir,obj.UiDir);
                catch MEpreview
                    obj.Results = struct('title',{},'file',{},'url',{},'path',{});
                    obj.appendLog(['NOTICE: figure previews unavailable: ' MEpreview.message]);
                end
                obj.Progress.elapsedSeconds = elapsedSeconds(obj.RunStartedAt);
                obj.appendLog(obj.StatusDetail);
            catch ME
                obj.IsRunning = false;
                if strcmp(ME.identifier,'PHASE_Model:hardStopped')
                    obj.Status = 'stopped';
                    obj.StatusDetail = 'Processing stopped by the user';
                    obj.Progress.phase = 'Stopped';
                    obj.appendLog('Hard stop completed at a safe numerical checkpoint.');
                else
                    obj.Status = 'error';
                    obj.StatusDetail = ME.message;
                    obj.Progress.phase = 'Processing failed';
                    obj.appendLog(['Processing failed [' ME.identifier ']: ' ME.message]);
                    obj.appendLog(getReport(ME,'extended','hyperlinks','off'));
                    obj.showError('PHASE Model processing failed',ME.message);
                end
                obj.Progress.elapsedSeconds = elapsedSeconds(obj.RunStartedAt);
            end
            obj.Engine.StopRequested = false;
            obj.StopRequested = false;
            obj.endDiary();
            obj.sendState();
        end

        function requestHardStop(obj)
            %REQUESTHARDSTOP Ask the engine to stop at its next safe checkpoint.
            if ~obj.IsRunning || obj.StopRequested, return; end
            obj.StopRequested = true;
            if ~isempty(obj.Engine) && isvalid(obj.Engine)
                obj.Engine.StopRequested = true;
            end
            obj.StatusDetail = 'Hard stop requested; stopping at the next safe checkpoint';
            obj.Progress.phase = 'Stopping…';
            obj.appendLog('HARD STOP requested by the user.');
            obj.sendStatus();
            drawnow;
        end

        function onProgress(obj,progress)
            %ONPROGRESS Engine progress callback: update and send the status.
            obj.Progress.percentage = max(0,min(100,double(progress.percentage)));
            obj.Progress.phase = char(string(progress.phase));
            obj.Progress.elapsedSeconds = elapsedSeconds(obj.RunStartedAt);
            obj.StatusDetail = obj.Progress.phase;
            obj.sendStatus();
        end

        %% Area of interest and map
        function estimatePsBoundsFromPayload(obj,payload)
            %ESTIMATEPSBOUNDSFROMPAYLOAD Set the AOI to the full extent of the PS.
            if obj.IsRunning, return; end
            candidate = obj.payloadConfig(payload);
            bounds = phase_model.estimatePsBoundingBox(candidate.filepathIN);
            candidate.flag_AOIbb = true;
            candidate.lonMinAOI = bounds(1);
            candidate.lonMaxAOI = bounds(2);
            candidate.latMinAOI = bounds(3);
            candidate.latMaxAOI = bounds(4);
            candidate.aoi_polygon_lonlat = bboxPolygon(bounds);
            obj.Config = candidate;
            obj.MapPolygon = candidate.aoi_polygon_lonlat;
            obj.MapAoiFootprints = struct([]);
            obj.IsDirty = ~phase_model.configsEqual(candidate,obj.SavedConfig);
            obj.Status = 'idle';
            obj.StatusDetail = 'Full PS extent estimated; Start will save it';
            obj.appendLog(sprintf( ...
                'AOI set to full PS extent: lon %.6f to %.6f, lat %.6f to %.6f.', ...
                bounds(1),bounds(2),bounds(3),bounds(4)));
            obj.sendState();
        end

        function importAoiGridFromPayload(obj,payload)
            %IMPORTAOIGRIDFROMPAYLOAD Use the AOI and grid of another project.
            %   The user picks the other project's folder; see
            %   phase_model.aoiGridFromProject.
            if obj.IsRunning, return; end
            candidate = obj.payloadConfig(payload);
            startFolder = fileparts(obj.ProjectDir);
            sourceRoot = uigetdir(startFolder, ...
                'Select the PHASE project whose AOI and grid to use');
            if isequal(sourceRoot,0), return; end
            [candidate,message] = phase_model.aoiGridFromProject( ...
                candidate,sourceRoot,obj.ProjectDir);
            if strcmp(message,'AOI and grid are already shared by all tracks of this project.')
                obj.StatusDetail = message;
                obj.appendLog(message);
                obj.sendState();
                return
            end
            obj.Config = candidate;
            obj.MapAoiFootprints = struct([]);
            obj.refreshMapAoi(true);
            obj.IsDirty = ~phase_model.configsEqual(candidate,obj.SavedConfig);
            obj.Status = 'idle';
            obj.StatusDetail = 'AOI and grid imported; Start will save them';
            obj.appendLog(message);
            warningText = phase_model.aoiCoverage(candidate,obj.ProjectDir);
            if ~isempty(warningText)
                obj.StatusDetail = warningText;
                obj.appendLog(['Warning: ' warningText]);
                uialert(obj.UIFigure,warningText,'AOI coverage','Icon','warning');
            end
            obj.sendState();
        end

        function applyDefaultPsBounds(obj)
            %APPLYDEFAULTPSBOUNDS Show the PS extent and use it as AOI if none is set.
            %   Preserve the project AOI when the input track changes.
            inputPath = char(string(obj.Config.filepathIN));
            obj.MapPsExtent = zeros(0,2);
            if isempty(strtrim(inputPath)) || ~isfile(inputPath)
                obj.MapPolygon = configPolygon(obj.Config);
                return
            end
            try
                bounds = phase_model.estimatePsBoundingBox(inputPath);
                obj.MapPsExtent = bboxPolygon(bounds);
                existingPolygon = configPolygon(obj.Config);
                hasShapefile = ~obj.Config.flag_AOIbb && ...
                    ~isempty(strtrim(char(string(obj.Config.filepathAOI))));
                if ~isempty(existingPolygon) || hasShapefile
                    obj.MapPolygon = existingPolygon;
                    return
                end
                obj.Config.flag_AOIbb = true;
                obj.Config.lonMinAOI = bounds(1);
                obj.Config.lonMaxAOI = bounds(2);
                obj.Config.latMinAOI = bounds(3);
                obj.Config.latMaxAOI = bounds(4);
                obj.Config.aoi_polygon_lonlat = bboxPolygon(bounds);
                obj.MapPolygon = obj.Config.aoi_polygon_lonlat;
                obj.IsDirty = ~phase_model.configsEqual( ...
                    obj.Config,obj.SavedConfig);
                obj.appendLog(sprintf( ...
                    ['Default AOI fitted to the PS extent: lon %.6f to %.6f, ' ...
                     'lat %.6f to %.6f.'], ...
                    bounds(1),bounds(2),bounds(3),bounds(4)));
            catch ME
                obj.appendLog(['Could not initialise the AOI from the PS file [' ...
                    ME.identifier ']: ' ME.message]);
            end
        end

        function refreshMapAoi(obj,logFailures)
            %REFRESHMAPAOI Update the map AOI from the polygon or the shapefile.
            %   With LOGFAILURES true, the outcome is reported in the log.
            if nargin < 2, logFailures = false; end
            obj.MapAoiFootprints = struct([]);
            if obj.Config.flag_AOIbb
                obj.MapPolygon = configPolygon(obj.Config);
                return
            end
            obj.MapPolygon = zeros(0,2);
            shapefilePath = char(string(obj.Config.filepathAOI));
            if isempty(strtrim(shapefilePath)) || ~isfile(shapefilePath), return; end
            try
                [~,segments,info] = phase_model.readAoiShapefile( ...
                    shapefilePath,obj.Config.filepathIN);
                [~,shapefileName,extension] = fileparts(shapefilePath);
                features = repmat(struct('id','','name','','source','', ...
                    'selected',true,'coordinates',zeros(0,2)),1,numel(segments));
                for partIndex = 1:numel(segments)
                    features(partIndex).id = sprintf('aoi-shapefile-%d',partIndex);
                    features(partIndex).name = sprintf('Selected AOI · part %d',partIndex);
                    features(partIndex).source = [shapefileName extension];
                    features(partIndex).selected = true;
                    features(partIndex).coordinates = segments{partIndex};
                end
                obj.MapAoiFootprints = features;
                if logFailures
                    obj.appendLog(sprintf( ...
                        'AOI shapefile displayed on map: %s (%d polygon part(s), %s coordinates).', ...
                        shapefilePath,info.partCount,info.coordinateType));
                end
            catch ME
                if logFailures
                    obj.appendLog(['Could not display the selected AOI shapefile [' ...
                        ME.identifier ']: ' ME.message]);
                end
            end
        end

        function mapAoiChanged(obj,payload)
            %MAPAOICHANGED Store the AOI polygon drawn on the map.
            if obj.IsRunning, return; end
            if ~isstruct(payload) || ~isfield(payload,'polygon') || ~isfield(payload,'bbox')
                error('PHASE_Model:invalidMapAOI', ...
                    'The map did not provide polygon and bounding-box data.');
            end
            polygon = phase_model.polygonCoordinates(payload.polygon);
            bbox = payload.bbox;
            required = {'minLon','maxLon','minLat','maxLat'};
            if size(polygon,1)<3 || size(polygon,2)~=2 || ...
                    ~all(cellfun(@(name) isfield(bbox,name),required))
                error('PHASE_Model:invalidMapAOI', ...
                    'Draw a polygon with at least three valid vertices.');
            end
            values = cellfun(@(name) double(bbox.(name)),required);
            if any(~isfinite(values)) || values(1)>=values(2) || values(3)>=values(4)
                error('PHASE_Model:invalidMapBounds','The polygon bounding box is invalid.');
            end
            if ~isequal(polygon(1,:),polygon(end,:)), polygon(end+1,:)=polygon(1,:); end
            obj.MapPolygon = polygon;
            obj.MapAoiFootprints = struct([]);
            obj.Config.flag_AOIbb = true;
            obj.Config.aoi_polygon_lonlat = polygon;
            obj.Config.lonMinAOI = values(1); obj.Config.lonMaxAOI = values(2);
            obj.Config.latMinAOI = values(3); obj.Config.latMaxAOI = values(4);
            obj.IsDirty = ~phase_model.configsEqual(obj.Config,obj.SavedConfig);
            obj.Status = 'idle'; obj.StatusDetail = 'AOI polygon updated; Start will save it';
            obj.appendLog(sprintf( ...
                'AOI polygon updated (%d vertices): lon %.6f..%.6f, lat %.6f..%.6f.', ...
                size(polygon,1)-1,values(1),values(2),values(3),values(4)));
            obj.sendState();
        end

        function cacheMapTiles(obj,payload)
            %CACHEMAPTILES Download satellite map tiles requested by the page.
            %   Runs python/scripts/cache_phase_map_tiles.py (at most 120 tiles per
            %   request). On failure the page falls back to the vector map.
            if obj.MapTileBusy || ~isstruct(payload) || ~isfield(payload,'requests'), return; end
            requests = payload.requests;
            if isempty(requests), return; end
            if numel(requests)>120
                obj.appendLog('Map tile request ignored because it exceeded the safe batch limit.');
                return
            end
            obj.MapTileBusy = true;
            requestPath = [tempname '.json']; outputPath = [tempname '.json'];
            cleanup = onCleanup(@() cleanupFiles({requestPath,outputPath})); %#ok<NASGU>
            try
                writeJson(requestPath,struct('requests',{requests}));
                cacheRoot = fullfile(obj.UiDir,'map_tiles');
                if ~isfolder(cacheRoot), mkdir(cacheRoot); end
                script = fullfile(obj.RootDir,'python','scripts','cache_phase_map_tiles.py');
                parts = {phase_model.resolvePythonPath(obj.Config.pythonPath),script, ...
                    '--cache-root',cacheRoot,'--requests',requestPath,'--output',outputPath};
                quoted = cellfun(@quoteCommandArgument,parts,'UniformOutput',false);
                [status,output] = phase_model.runCommandHidden( ...
                    obj.Engine,strjoin(quoted,' '),'Satellite map tiles');
                if status~=0 || ~isfile(outputPath)
                    error('PHASE:MapTileCacheFailed','%s',strtrim(output));
                end
                result = jsondecode(fileread(outputPath));
                keys = successfulTileKeys(result); failedCount = 0;
                if isfield(result,'failed'), failedCount = numel(result.failed); end
                sendEventToHTMLSource(obj.HTML,'MapTilesReady', ...
                    struct('keys',{keys},'failedCount',failedCount));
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

        %% Interface state
        function sendState(obj)
            %SENDSTATE Send the complete state (schema, configuration, map, logs).
            if isempty(obj.HTML) || ~isvalid(obj.HTML), return; end
            if isempty(obj.MapPsExtent)
                mapFootprints = struct([]);
            else
                mapFootprints = struct( ...
                    'id','ps-extent','name','PS extent', ...
                    'source','Selected displacement file','selected',false, ...
                    'coordinates',obj.MapPsExtent);
            end
            if ~isempty(obj.MapAoiFootprints)
                if isempty(mapFootprints)
                    mapFootprints = obj.MapAoiFootprints;
                else
                    mapFootprints = [mapFootprints obj.MapAoiFootprints];
                end
            end
            mapState = struct('coastlines',{obj.MapBase}, ...
                'footprints',{mapFootprints},'polygon',obj.MapPolygon);
            state = struct( ...
                'kind','state', ...
                'version',phase_project.displayVersion(obj.RootDir), ...
                'schema',phase_model.schema(), ...
                'config',phase_model.configToUi(obj.Config), ...
                'inputSource',obj.InputSource,'datedInput',~isnat(obj.InputDate), ...
                'rootDir',obj.ProjectDir, ...
                'status',obj.Status, ...
                'statusDetail',obj.StatusDetail, ...
                'dirty',obj.IsDirty, ...
                'running',obj.IsRunning, ...
                'progress',obj.Progress, ...
                'map',mapState, ...
                'logs',{obj.Logs}, ...
                'liveLogUrl',obj.LiveLogUrl, ...
                'results',{obj.Results}, ...
                'resultsDir',obj.ResultsDir, ...
                'combine',obj.combineState());
            try, obj.HTML.Data = state; drawnow limitrate; catch, end
        end

        function combineAction(obj,name,payload)
            %COMBINEACTION Geometry combination page: add, remove, run, open.
            %   Model results come from this project or from other PHASE
            %   projects (one project per track or sensor); see
            %   phase_combine.combine.
            if obj.IsRunning, return; end
            switch name
                case 'combinerefresh'
                    obj.CombinePageOpened = true;
                case 'combineadd'
                    folder = '';
                    if isstruct(payload) && isfield(payload,'folder')
                        folder = char(string(payload.folder));
                    end
                    if isempty(folder)
                        folder = uigetdir(obj.modelOutputRoot(), ...
                            'Select a Displacement Modeling output folder (output_NNN)');
                        if isequal(folder,0), return; end
                    end
                    model = phase_combine.readModel(folder,true);
                    reason = phase_combine.eligibility(model);
                    if ~isempty(obj.CombineModels) && isempty(reason)
                        reason = phase_combine.gridCompatibility(obj.CombineModels{1},model, ...
                            obj.CombineSettings.nodeTolerance);
                    end
                    if ~isempty(reason)
                        error('PHASE_Combine:notCombinable','%s',reason);
                    end
                    folders = cellfun(@(m) m.folder,obj.CombineModels,'UniformOutput',false);
                    if any(strcmp(folders,model.folder)), return; end
                    obj.CombineModels{end+1} = model;
                    obj.appendLog(['Combination: added ' model.label '.']);
                case 'combinelookside'
                    % A missing SNAP side requires an explicit per-model choice.
                    index = double(payload.index);
                    side = char(string(payload.side));
                    if index >= 1 && index <= numel(obj.CombineModels) && ...
                            any(strcmp(side, {'right', 'left'}))
                        obj.CombineModels{index}.lookSide = side;
                        obj.CombineModels{index}.lookSideVerified = true;
                        obj.CombineModels{index}.lookSideSource = 'User confirmed in Combine geometries';
                        obj.appendLog(sprintf('User confirmed %s acquisition for %s.', ...
                            side, obj.CombineModels{index}.label));
                    end
                case 'combinereference'
                    obj.CombineAllowReference = isstruct(payload) && ...
                        isfield(payload,'allow') && logical(payload.allow);
                case 'combineremove'
                    index = double(payload.index);
                    if index >= 1 && index <= numel(obj.CombineModels)
                        obj.CombineModels(index) = [];
                    end
                case {'combinesettings','combinerun'}
                    options = obj.CombineSettings;
                    for field = {'stepDays','components','maxNorthAmplification'}
                        if isstruct(payload) && isfield(payload,field{1}) && ~isempty(payload.(field{1}))
                            value = payload.(field{1});
                            if ischar(value) || isstring(value)
                                numeric = str2double(value);
                                if isfinite(numeric), value = numeric; end
                            end
                            options.(field{1}) = value;
                        end
                    end
                    try
                        options = phase_combine.defaultOptions(options);
                    catch ME
                        if strcmp(name,'combinesettings')
                            sendEventToHTMLSource(obj.HTML,'CombineSettingsError',ME.message);
                            return
                        end
                        rethrow(ME)
                    end
                    obj.CombineSettings = options;
                    if strcmp(name,'combinesettings')
                        obj.sendState();
                        return
                    end
                    options.allowDifferentReference = obj.CombineAllowReference;
                    obj.StopRequested = false;
                    obj.RunStartedAt = datetime('now');
                    obj.IsRunning = true;
                    obj.Status = 'running';
                    obj.StatusDetail = 'Preparing model covariance factors';
                    obj.sendState();
                    cleanup = onCleanup(@() obj.finishCombination()); %#ok<NASGU>
                    options.stopCheck = @() phase_model.throwIfStopped(obj);
                    options.progressCallback = @(p,m) obj.combinationProgress(p,m);
                    obj.appendLog('Combination: started.');
                    models = cell(size(obj.CombineModels));
                    for k = 1:numel(models)
                        selected = obj.CombineModels{k};
                        m = phase_combine.readModel(selected.folder);
                        for field = {'lookSide','lookSideVerified','lookSideSource'}
                            if isfield(selected,field{1}), m.(field{1}) = selected.(field{1}); end
                        end
                        models{k} = m;
                    end
                    result = phase_combine.combine(models,options);
                    obj.CombineOutput = phase_combine.write(result,obj.modelOutputRoot());
                    obj.appendLog(sprintf('Combination (%s: %s) saved in %s.', ...
                        result.mode,strjoin(result.components,', '),obj.CombineOutput));
                case 'combineopen'
                    if isfolder(obj.CombineOutput), openFolder(obj.CombineOutput); end
            end
            obj.sendState();
        end

        function combinationProgress(obj, percentage, message)
            %COMBINATIONPROGRESS Update status without replacing edited forms.
            obj.StatusDetail = message;
            obj.Progress.percentage = percentage;
            obj.Progress.phase = message;
            obj.sendStatus();
            drawnow;
        end

        function finishCombination(obj)
            %FINISHCOMBINATION Release the busy guard on success, error or stop.
            obj.IsRunning = false;
            obj.StopRequested = false;
            obj.Status = 'idle';
            obj.StatusDetail = 'Combination finished';
            obj.sendState();
        end

        function folder = modelOutputRoot(obj)
            %MODELOUTPUTROOT Folder holding this project's model outputs.
            folder = obj.ProjectDir;
            if ~strcmp(obj.ProjectDir,obj.RootDir)
                projectPaths = phase_project.paths(obj.ProjectDir);
                folder = projectPaths.model;
                if ~isfolder(folder), mkdir(folder); end
            end
        end

        function state = combineState(obj)
            %COMBINESTATE Models, checks and outputs of the combination page.
            chosen = cellfun(@(m) m.folder,obj.CombineModels,'UniformOutput',false);
            listing = struct('isdir',{});
            if obj.CombinePageOpened
                listing = dir(fullfile(obj.modelOutputRoot(),'output_*'));
            end
            rows = {};
            keep = false(size(obj.CombineCatalog));
            for k = reshape(find([listing.isdir]),1,[])
                folder = fullfile(listing(k).folder,listing(k).name);
                selected = find(strcmp(chosen,folder),1);
                if ~isempty(selected)
                    rows{end+1} = obj.combineRow(folder,obj.CombineModels{selected},selected,''); %#ok<AGROW>
                    continue
                end
                file = dir(fullfile(folder,'files','mat','modelSeries.mat'));
                modified = listing(k).datenum;
                if ~isempty(file), modified = file.datenum; end
                cached = find(strcmp({obj.CombineCatalog.folder},folder),1);
                if isempty(cached) || obj.CombineCatalog(cached).modified ~= modified
                    m = [];
                    reason = '';
                    try
                        m = phase_combine.readModel(folder,true);
                        reason = phase_combine.eligibility(m);
                    catch ME
                        if strcmp(ME.identifier,'PHASE_Combine:modelMissing')
                            reason = 'Model metadata unavailable. Rerun Displacement Modeling.';
                        else
                            reason = ME.message;
                        end
                    end
                    if isempty(cached), cached = numel(obj.CombineCatalog)+1; end
                    obj.CombineCatalog(cached) = struct('folder',folder,'modified',modified, ...
                        'model',m,'reason',reason);
                end
                keep(cached) = true;
                entry = obj.CombineCatalog(cached);
                reason = entry.reason;
                if isempty(reason) && ~isempty(obj.CombineModels)
                    reason = phase_combine.gridCompatibility(obj.CombineModels{1},entry.model, ...
                        obj.CombineSettings.nodeTolerance);
                end
                rows{end+1} = obj.combineRow(folder,entry.model,[],reason); %#ok<AGROW>
            end
            obj.CombineCatalog = obj.CombineCatalog(keep);
            % Include selected outputs from other projects in the same list.
            folders = cellfun(@(row) row.folder,rows,'UniformOutput',false);
            for k = reshape(find(~ismember(chosen,folders)),1,[])
                rows{end+1} = obj.combineRow(chosen{k},obj.CombineModels{k},k,''); %#ok<AGROW>
            end
            report = struct('ok',false,'mode','','messages',struct('level',{},'text',{}), ...
                'referenceDiffers',false);
            if numel(obj.CombineModels) >= 2
                options = obj.CombineSettings;
                options.allowDifferentReference = obj.CombineAllowReference;
                checked = phase_combine.check(obj.CombineModels,options);
                report = struct('ok',checked.ok,'mode',checked.mode,'messages',checked.messages, ...
                    'referenceDiffers',checked.referenceDiffers);
            end
            state = struct('rows',{rows},'selectedCount',numel(chosen),'report',report, ...
                'output',obj.CombineOutput,'allowDifferentReference',obj.CombineAllowReference);
        end

        function row = combineRow(~,folder,model,index,reason)
            % Build a lightweight display record without series or covariance arrays.
            [~,name] = fileparts(folder);
            row = struct('folder',folder,'label',name,'reason',reason,'orbit','', ...
                'detail','','selected',~isempty(index),'index',index,'lookSide','','lookSideVerified',false);
            if isempty(model), return; end
            if isfield(model,'track') && ~isempty(model.track)
                row.label = [model.track ' · ' name];
            elseif ~isempty(model.project)
                row.label = [model.project ' · ' name];
            end
            row.orbit = model.orbit;
            row.detail = sprintf('%s %s · heading %.1f° · %s to %s · %d nodes · Run %s', ...
                model.projDim,model.procType,model.headingDeg, ...
                char(model.dates(1),'yyyy-MM-dd'),char(model.dates(end),'yyyy-MM-dd'), ...
                size(model.xy,1),char(model.runDate,'yyyy-MM-dd HH:mm'));
            row.lookSide = model.lookSide;
            row.lookSideVerified = model.lookSideVerified;
        end

        function sendStatus(obj)
            %SENDSTATUS Send only status and progress, cheap enough during a run.
            if isempty(obj.HTML) || ~isvalid(obj.HTML), return; end
            state = struct( ...
                'status',obj.Status, ...
                'statusDetail',obj.StatusDetail, ...
                'dirty',obj.IsDirty, ...
                'running',obj.IsRunning, ...
                'progress',obj.Progress);
            try
                sendEventToHTMLSource(obj.HTML,'PhaseStatus',state);
                drawnow limitrate
            catch
            end
        end

        function showError(obj,titleText,message)
            %SHOWERROR Show an error dialog, ignoring failures (e.g. figure closed).
            try
                uialert(obj.UIFigure,message,titleText,'Icon','error');
            catch
            end
        end

        %% Results
        function openResult(obj,payload)
            %OPENRESULT Open a figure of the last run, or its folder.
            %   PAYLOAD.index is a 1-based index into Results; without it
            %   the output folder of the run is opened.
            index = 0;
            if isstruct(payload) && isfield(payload,'index'), index = double(payload.index); end
            if index >= 1 && index <= numel(obj.Results) && index == round(index)
                pathValue = obj.Results(index).path;
                if isfile(pathValue), openFolder(pathValue); end
            elseif isfolder(obj.ResultsDir)
                openFolder(obj.ResultsDir);
            end
        end

        %% Logs
        function configureLiveLog(obj)
            %CONFIGURELIVELOG Choose the diary file for this session.
            runtimeDir = fullfile(obj.UiDir,'runtime_logs');
            if ~isfolder(runtimeDir), mkdir(runtimeDir); end
            fileName = ['model_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS')) '.log'];
            obj.LiveLogFile = fullfile(runtimeDir,fileName);
            obj.LiveLogUrl = ['runtime_logs/' fileName];
        end

        function beginDiary(obj)
            %BEGINDIARY Start recording the command window to the live log.
            obj.endDiary();
            try
                obj.configureLiveLog();
                diary(obj.LiveLogFile);
                diary on
                obj.DiaryActive = true;
            catch ME
                obj.appendLog(['Live diary unavailable: ' ME.message]);
            end
        end

        function endDiary(obj)
            %ENDDIARY Stop recording and copy the log into the project.
            if ~obj.DiaryActive, return; end
            try, diary off; catch, end
            obj.DiaryActive = false;
            if ~strcmp(obj.ProjectDir,obj.RootDir) && isfile(obj.LiveLogFile)
                try
                    projectPaths = phase_project.paths(obj.ProjectDir);
                    [~,name,extension] = fileparts(obj.LiveLogFile);
                    copyfile(obj.LiveLogFile, ...
                        fullfile(projectPaths.logs,[name extension]),'f');
                catch ME
                    obj.appendLog(['Could not save project log: ' ME.message]);
                end
            end
        end
    end
end

%% Local helpers
function position = centeredPosition(width,height)
%CENTEREDPOSITION Figure position of WIDTHxHEIGHT centred on the screen.
screen = get(groot,'ScreenSize');
width = min(width,max(1000,screen(3)-80));
height = min(height,max(720,screen(4)-100));
position = [max(1,(screen(3)-width)/2) max(1,(screen(4)-height)/2) width height];
end

function value = ternary(condition,whenTrue,whenFalse)
%TERNARY Return WHENTRUE if CONDITION is true, otherwise WHENFALSE.
if condition, value = whenTrue; else, value = whenFalse; end
end

function value = elapsedSeconds(startedAt)
%ELAPSEDSECONDS Seconds since STARTEDAT (0 if empty).
if isempty(startedAt), value = 0; else, value = max(0,seconds(datetime('now')-startedAt)); end
end

function openFolder(pathValue)
%OPENFOLDER Open a folder in the system file browser.
if ispc
    winopen(pathValue);
elseif ismac
    system(['open ' quoteShell(pathValue)]);
else
    system(['xdg-open ' quoteShell(pathValue) ' >/dev/null 2>&1 &']);
end
end

function value = quoteShell(raw)
%QUOTESHELL Quote a value for a POSIX shell command.
value = ['''' strrep(char(string(raw)),'''','''"''"''') ''''];
end

function value = quoteCommandArgument(raw)
%QUOTECOMMANDARGUMENT Quote a command-line argument with double quotes.
value = char(string(raw)); value = strrep(value,'"','""'); value = ['"' value '"'];
end

function writeJson(pathValue,value)
%WRITEJSON Write VALUE as compact JSON to PATHVALUE.
fid = fopen(pathValue,'w');
if fid==-1, error('PHASE:CannotWriteJSON','Cannot write %s.',pathValue); end
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'%s',jsonencode(value));
end

function cleanupFiles(paths)
%CLEANUPFILES Delete the given files, ignoring errors.
for k=1:numel(paths)
    if isfile(paths{k}), try, delete(paths{k}); catch, end, end
end
end

function polygon = configPolygon(config)
%CONFIGPOLYGON AOI polygon stored in CONFIG, or its bounding box.
%   Returns an empty 0x2 matrix when the AOI comes from a shapefile or the
%   bounds are invalid.
polygon = config.aoi_polygon_lonlat;
if ~config.flag_AOIbb
    polygon = zeros(0,2);
elseif isempty(polygon)
    bounds = [config.lonMinAOI config.lonMaxAOI config.latMinAOI config.latMaxAOI];
    if all(isfinite(bounds)) && bounds(1)<bounds(2) && bounds(3)<bounds(4)
        polygon = bboxPolygon(bounds);
    else
        polygon = zeros(0,2);
    end
end
end

function polygon = bboxPolygon(bounds)
%BBOXPOLYGON Closed polygon of BOUNDS = [lonMin lonMax latMin latMax].
polygon = [bounds(1) bounds(3); bounds(2) bounds(3); ...
    bounds(2) bounds(4); bounds(1) bounds(4); bounds(1) bounds(3)];
end

function keys = successfulTileKeys(result)
%SUCCESSFULTILEKEYS Keys of the tiles downloaded by the tile cache script.
keys = {};
if isstruct(result) && isfield(result,'successful') && ...
        isstruct(result.successful) && isfield(result.successful,'key')
    keys = cellstr(string({result.successful.key}));
end
end
