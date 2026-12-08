import re


def _text(path):
    return path.read_text(encoding="utf-8")


def test_stamps_app_has_a_text_launcher_and_no_new_mlapp(phase_root):
    preproc = phase_root / "PHASE_Preprocessing"
    assert (preproc / "PHASE_StaMPS.m").is_file()
    assert not (preproc / "PHASE_StaMPS.mlapp").exists()
    launcher = _text(preproc / "PHASE_StaMPS.m")
    assert "phase_stamps.App" in launcher
    assert "resolveLauncherDir" in launcher
    assert "fullfile(invocationDir,'..','PHASE_Preprocessing')" in launcher
    assert "runtimeAssetsMissing" in launcher
    assert "input_StaMPS.mat" not in launcher


def test_stamps_app_bootstraps_missing_configuration_from_project_metadata(phase_root):
    package = phase_root / "PHASE_Preprocessing" / "+phase_stamps"
    detector = _text(package / "autoDetectConfig.m")
    controller = _text(package / "App.m")

    assert "projectFolder = char(java.io.File(fileparts(preprocFolder)).getCanonicalPath())" in detector
    assert "cfg.project_path = projectFolder" in detector
    assert "'project_path'" in detector
    assert "No input_StaMPS.mat was found" in controller
    assert "select the StaMPS" in controller
    assert "press Save to create it" in controller
    assert "phase_stamps.findStaMPSInstallation" in detector


def test_stamps_app_preflights_complete_stamps_runtime_before_processing(phase_root):
    package = phase_root / "PHASE_Preprocessing" / "+phase_stamps"
    controller = _text(package / "App.m")
    validator = _text(package / "validateConfig.m")
    inspector = _text(package / "inspectStaMPSInstallation.m")
    runtime = _text(package / "prepareRuntime.m")

    assert "phase_stamps.prepareRuntime(candidate)" in controller
    assert "phase_stamps.inspectStaMPSInstallation" in validator
    for executable in (
        "calamp.exe",
        "cpxsum.exe",
        "pscphase.exe",
        "pscdem.exe",
        "psclonlat.exe",
        "selpsc_patch.exe",
        "selsbc_patch.exe",
        "triangle.exe",
        "snaphu.exe",
    ):
        assert executable in inspector
    assert "addpath(genpath(stampsRoot))" in runtime
    assert "setenv('PATH'" in runtime
    assert "TRAIN runtime ready" in runtime


def test_stamps_app_default_config_is_fully_represented_in_ui_schema(phase_root):
    package = phase_root / "PHASE_Preprocessing" / "+phase_stamps"
    defaults = set(re.findall(r"^cfg\.(\w+)\s*=", _text(package / "defaultConfig.m"), re.M))
    schema_fields = set(re.findall(r"item\('([^']+)'", _text(package / "schema.m")))
    synthetic = {
        "stamps_preparation": "prepare_data",
        "train_flag": "train_enabled",
        "year_0": "initial_date",
        "month_0": "initial_date",
        "day_0": "initial_date",
        "ref_centre_lonlat": "ref_centre_lon",
        "ref_centre_lonlat_w": "ref_centre_lon_w",
    }
    missing = {field for field in defaults if field not in schema_fields and field not in synthetic and field != "psi_source_dataset"}
    assert not missing
    assert set(synthetic.values()) <= schema_fields
    assert "density_rand" in schema_fields


def test_stamps_app_backend_retains_stable_engine_with_explicit_export_customizations(phase_root):
    generated = _text(
        phase_root
        / "PHASE_Preprocessing"
        / "+phase_stamps"
        / "runProcessing.m"
    )
    assert "load('input_StaMPS.mat'" in generated
    assert "stamps(stamps_first_step, stamps_last_step)" in generated
    assert "phase_stamps.wrappedPhaseSubset" in generated
    assert "trainCorrectionApplied" in generated
    assert "ts_export_batch" in generated


def test_stamps_app_backend_uses_density_selection_and_full_step_range(phase_root):
    backend = _text(
        phase_root
        / "PHASE_Preprocessing"
        / "+phase_stamps"
        / "runProcessing.m"
    )
    assert "if strcmpi(select_method, 'DENSITY')" in backend
    assert "setparm('density_rand', density_rand)" in backend
    assert "stamps(stamps_first_step, stamps_last_step); % execute the complete range" in backend
    assert "stamps(stamps_first_step,7)" not in backend


def test_stamps_app_controller_runs_native_psi_engine(phase_root):
    controller = _text(
        phase_root / "PHASE_Preprocessing" / "+phase_stamps" / "App.m"
    )
    assert "phase_stamps.runProcessing(adapter)" in controller


def test_stamps_app_offers_hub_model_transition_only_after_success(phase_root):
    controller = _text(
        phase_root / "PHASE_Preprocessing" / "+phase_stamps" / "App.m"
    )
    assert "if result.ok\n                obj.offerModelLaunch();" in controller
    assert "obj.UIFigure.UserData.offerNextStage('stamps')" in controller
    assert "PHASE_Model();" not in controller


def test_stamps_app_exports_only_ps_time_series_not_atmospheric_delay(phase_root):
    backend = _text(
        phase_root / "PHASE_Preprocessing" / "+phase_stamps" / "runProcessing.m"
    )
    assert "Displacement time series export started" in backend
    assert "ps_plot('v-dao'" in backend
    assert "No separate atmosphere time-series CSV is generated" in backend
    assert "Atmosphere time series export" not in backend
    assert "_ATMOSPHERE.xlsx" not in backend
    assert "_ATMOSPHERE.csv" not in backend
    assert "save(strcat('Atmosphere_'" not in backend


def test_stamps_app_radar_grid_diagnostics_belong_to_interactive_panel(phase_root):
    package = phase_root / "PHASE_Preprocessing" / "+phase_stamps"
    defaults = _text(package / "defaultConfig.m")
    schema = _text(package / "schema.m")
    controller = _text(package / "App.m")
    exporter = _text(package / "exportGridDiagnostics.m")

    assert "export_grid_diagnostics" not in defaults
    assert "export_grid_diagnostics" not in schema
    assert "candidate.export_grid_diagnostics" not in controller
    assert "case 'exportgridmap'" in controller
    assert "phase_stamps.exportGridDiagnostics" in controller
    for source in ("ps1.mat", "da1.mat", "select1.mat", "weed1.mat"):
        assert source in exporter
    assert "psclonlat.in" in exporter
    assert "original_grid" in exporter
    assert "interpolated_from_ps1" in exporter
    assert "selpsc.in" in exporter
    assert "AzimuthPixel" in exporter
    assert "RangePixel" in exporter
    assert "Sopravvive al weeding (patch-local ps2)" in exporter
    assert "DiagnosticaGriglia_DA_%s.png" in exporter
    assert "DiagnosticaGriglia_Stadi_%s.png" in exporter
    assert "DiagnosticaGriglia_Stadi_%s.csv" in exporter
    assert "geobasemap(ax,'satellite')" in exporter


def test_stamps_app_run_monitor_streams_matlab_and_external_output_without_cmd_windows(phase_root):
    preprocessing = phase_root / "PHASE_Preprocessing"
    package = preprocessing / "+phase_stamps"
    controller = _text(package / "App.m")
    backend = _text(package / "runProcessing.m")
    runner = _text(package / "runCommandHidden.m")
    html = _text(preprocessing / "phase_stamps_ui" / "index.html")
    js = _text(preprocessing / "phase_stamps_ui" / "app.js")

    assert "diary(obj.LiveLogFile)" in controller
    assert "state.liveLogUrl = obj.LiveLogUrl" in controller
    assert "runtime_logs/" in controller
    assert "fetch(`${url}${separator}v=${Date.now()}`" in js
    assert "window.setInterval(pollLiveLog, 500)" in js
    assert "blocking-overlay" not in html + js
    assert "java.lang.ProcessBuilder" in runner
    assert "redirectErrorStream(true)" in runner
    assert "java.lang.String(getenv('PATH'))" in runner
    assert "pathKey = 'Path'" in runner
    assert "cmd.exe" in runner
    assert "phase_stamps.runCommandHidden" in backend
    assert "stamps.mt_prep_snap" in backend
    assert "getenv('PHASE_PYTHON')" in backend
    assert "export PYTHONPATH=" in backend
    assert "mt_prep_snap_status = system" not in backend
    assert "dos('where snaphu')" not in backend
    assert "PHASE Run monitor" in backend


def test_stamps_app_repairs_known_upstream_ps_select_typo_before_processing(phase_root):
    package = phase_root / "PHASE_Preprocessing" / "+phase_stamps"
    controller = _text(package / "App.m")
    repair = _text(package / "repairStaMPSCompatibility.m")

    assert "phase_stamps.repairStaMPSCompatibility" in controller
    assert "sfprintf(" in repair
    assert "strrep(source, 'sfprintf(', 'sprintf(')" in repair
    assert ".phase-original" in repair
    assert "gamma_stdev_reject > 0" in repair


def test_stamps_app_range_calendar_and_ts_picker_are_native_to_the_new_app(phase_root):
    preprocessing = phase_root / "PHASE_Preprocessing"
    package = preprocessing / "+phase_stamps"
    schema = _text(package / "schema.m")
    controller = _text(package / "App.m")
    picker = _text(package / "openTsPicker.m")
    html = _text(preprocessing / "phase_stamps_ui" / "index.html")
    js = _text(preprocessing / "phase_stamps_ui" / "app.js")
    css = _text(preprocessing / "phase_stamps_ui" / "styles.css")

    assert "item('master_date', 'Master date', 'project', 'date'" in schema
    assert 'control.type = "date"' in js
    assert "dateInputValue" in js
    assert "compactDate" in js
    assert 'style.marginLeft = `${left}%`' in js
    assert "margin-left .25s ease" in css
    assert "TSPickerOverlay" in controller
    assert "TSPickerContainer" in controller
    assert "obj.UIFigure.AutoResizeChildren = 'off'" in controller
    assert "phase_stamps.openTsPicker" in controller
    assert "phase_stamps.renderTsPicker" in picker
    native_picker = _text(package / "renderTsPicker.m")
    assert "geoaxes(mapHost)" in native_picker
    assert "ts_export_batch(matPath" in native_picker
    assert "WindowButtonDownFcn" in native_picker
    assert "uifigure(" not in picker
    assert "Point-by-point selection is optional" in html
    assert "CloseTsPicker" in js
    assert "TSPickerCleanup" in controller


def test_stamps_dataset_bar_and_progress_are_integrated(phase_root):
    hub = _text(phase_root / "+phase_hub" / "App.m")
    bar = _text(phase_root / "PHASE_Stamps_Dataset_UI.html")
    ui = phase_root / "PHASE_Preprocessing" / "phase_stamps_ui"
    html = _text(ui / "index.html")
    js = _text(ui / "app.js")
    assert "PHASE_Stamps_Dataset_UI.html" in hub
    assert "handleDatasetAction" in hub
    assert "border-radius:13px" in bar
    assert "advanced-toggle" not in html + js
    assert "Show all parameters" not in html
    assert "processing-progress-bar" in html
    assert "updateProgressFromLine" in js
    assert "patch ${index}" in js
    assert "open-picker-from-run" in html


def test_picker_uses_exported_correction_variant(phase_root):
    package = phase_root / "PHASE_Preprocessing" / "+phase_stamps"
    resolver = _text(package / "tsValueType.m")
    picker = _text(package / "openTsPicker.m")
    backend = _text(package / "runProcessing.m")
    assert "metadata.valueType" in resolver
    assert "{'v-do','v-dao','v-dso'}" in resolver
    assert "phase_stamps.tsValueType" in picker
    assert "'_series.json'" in backend
    chooser = _text(package / "chooseExportValueType.m")
    assert "valueType = 'v-dao'" in chooser
    assert "valueType = 'v-dso'" in chooser
    assert "phase_stamps.chooseExportValueType" in backend
    assert "step8CorrectionApplied" in backend
    assert "strcmp(export_atmosphere,'corrected')" in backend
    assert "phase_stamps.insertMasterEpoch" in backend


def test_export_atmosphere_choice_is_explicit_and_validated(phase_root):
    package = phase_root / "PHASE_Preprocessing" / "+phase_stamps"
    defaults = _text(package / "defaultConfig.m")
    schema = _text(package / "schema.m")
    validator = _text(package / "validateConfig.m")
    assert "cfg.export_atmosphere = 'corrected'" in defaults
    assert "Preserve old export behaviour" in _text(package / "loadConfig.m")
    assert "Atmospheric treatment of exported series" in schema
    assert "{'standard','corrected'}" in schema
    assert "requires StaMPS Step 8" in validator


def test_new_project_layout_is_readable_and_old_layout_stays_supported(phase_root):
    package = phase_root / "+phase_project"
    paths = _text(package / "paths.m")
    create = _text(package / "create.m")
    opener = _text(package / "open.m")
    assert "01_INPUT" in paths
    assert "02_PROCESSING_INTERNAL" in paths
    assert "03_RESULTS" in paths
    assert "04_LOGS" in paths
    assert all(layout in paths for layout in ("phase-project-v1", "phase-project-v2", "phase-project-v3"))
    assert "README_PROJECT.txt" in create
    assert "schemaVersion',3" in create
    assert all(layout in opener for layout in ("phase-project-v1", "phase-project-v2", "phase-project-v3"))


def test_stamps_app_provides_a_matlab_side_smoke_test(phase_root):
    self_test = _text(
        phase_root / "PHASE_Preprocessing" / "+phase_stamps" / "selfTest.m"
    )
    assert "phase_stamps.configToUi" in self_test
    assert "phase_stamps.uiToConfig" in self_test
    assert "phase_stamps.saveConfig" in self_test
    assert "phase_stamps.loadConfig" in self_test


def test_stamps_app_ui_uses_local_assets_and_matlab_events(phase_root):
    ui = phase_root / "PHASE_Preprocessing" / "phase_stamps_ui"
    html = _text(ui / "index.html")
    js = _text(ui / "app.js")
    css = _text(ui / "styles.css")
    assert '<link rel="stylesheet" href="styles.css">' in html
    assert '<script src="app.js"></script>' in html
    for logo in ("PHASE_logo.png", "PHASE_mod1b.png"):
        assert (ui / "assets" / logo).is_file()
        assert f'assets/{logo}' in html
    for phase_colour in ("rgb(53, 101, 207)", "rgb(203, 46, 108)", "rgb(69, 70, 70)"):
        assert phase_colour in css
    assert '"SF Pro Display"' in css
    assert "color-scheme: light" in css
    assert "http://" not in html + js + css
    assert "https://" not in html + js + css
    for event in ("Ready", "Load", "Save", "Start", "Browse", "OpenTsPicker"):
        assert f'"{event}"' in js
    assert "sendEventToMATLAB" in js
    assert 'addEventListener("DataChanged"' in js
    assert 'addEventListener("PhaseLog"' in js
    assert 'item.id === "percent_rand"' in js
    assert 'item.id === "density_rand"' in js
    assert 'item.id === "select_method"' in js
    assert '["run", "ts", "grid"].includes(PhaseUI.active)' in js
    assert "TRAIN tropospheric correction" in html
    assert '"Not applied"' in js


def test_stamps_app_contains_every_primary_user_action(phase_root):
    html = _text(
        phase_root / "PHASE_Preprocessing" / "phase_stamps_ui" / "index.html"
    )
    for element_id in (
        "load-button",
        "save-button",
        "start-button",
        "workdir",
        "open-error-log",
        "open-ts-picker",
    ):
        assert f'id="{element_id}"' in html


def test_start_saves_validated_psi_configuration_automatically(phase_root):
    controller = _text(
        phase_root / "PHASE_Preprocessing" / "+phase_stamps" / "App.m"
    )
    start = controller.split("function startFromPayload(obj, payload)", 1)[1].split(
        "function ", 1
    )[0]
    assert start.index("validateConfig(candidate, true)") < start.index(
        "saveConfig(obj.WorkDir, candidate)"
    ) < start.index("prepareRuntime(candidate)")
    assert "unsavedConfiguration" not in start
    ui = _text(
        phase_root / "PHASE_Preprocessing" / "phase_stamps_ui" / "app.js"
    )
    assert 'byId("start-button").disabled = Boolean(PhaseUI.state?.running)' in ui


def test_processing_context_covers_all_engine_app_properties(phase_root):
    package = phase_root / "PHASE_Preprocessing" / "+phase_stamps"
    backend = _text(package / "runProcessing.m")
    adapter = _text(package / "ProcessingContext.m")
    referenced = set(re.findall(r"app\.(\w+)", backend))
    helper_methods = {"log", "openTsPicker"}
    declared = set(re.findall(r"^\s{8}(\w+)\s*$", adapter, re.M)) | helper_methods
    assert referenced <= declared
