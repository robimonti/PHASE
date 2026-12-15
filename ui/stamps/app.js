"use strict";

/** State of the StaMPS interface (uihtml front end of phase_stamps.App). */
const PhaseUI = {
  bridge: null,
  state: null,
  config: {},
  schema: { groups: [], items: [] },
  active: "project",
  localDirty: false,
  logs: [],
  detected: new Set(),
  liveRaw: "",
  liveLines: [],
  liveTimer: null,
  runStartedAt: null,
  runProgress: { percentage: 0, phase: "Ready", step: 0 },
  progressLineCount: 0,
  areaMap: null,
  areaMapSource: "",
  qualityControls: null,
  gridView: null,
  referenceView: null,
  unwrapView: null,
  atmosphereView: null,
};

/** Names shown for the TRAIN tropospheric methods (tropo_method). */
const TROPO_METHOD_LABELS = {a_linear: "Linear height–phase", a_gacos: "GACOS", a_era5: "ERA5 (CDS / PyAPS)"};

/** uihtml entry point: connect the MATLAB bridge and request the first state. */
function setup(htmlComponent) {
  PhaseUI.bridge = htmlComponent;
  htmlComponent.addEventListener("DataChanged", () => receiveState(htmlComponent.Data));
  htmlComponent.addEventListener("PhaseLog", event => appendLog(event.Data));
  htmlComponent.addEventListener("PsiMap", event => {
    PhaseUI.areaMapSource = `${PhaseUI.config.project_path}|${PhaseUI.config.master_date}`;
    PhaseUI.areaMap.setData({ ...event.Data, polygon: PhaseUI.config.psi_polygon || [] });
    PhaseUI.qualityControls?.update(event.Data.quality);
    PhaseUI.state.psiMap = event.Data; updateAreaMessage();
  });
  htmlComponent.addEventListener("MapTilesReady", event => {
    PhaseUI.areaMap?.retryTiles(asArray(event.Data.keys));
    PhaseUI.gridView?.map.retryTiles(asArray(event.Data.keys));
    PhaseUI.referenceView?.map.retryTiles(asArray(event.Data.keys));
    PhaseUI.unwrapView?.map.retryTiles(asArray(event.Data.keys));
    PhaseUI.atmosphereView?.map.retryTiles(asArray(event.Data.keys));
  });
  htmlComponent.addEventListener("CdsSetupData", event => PhaseUI.atmosphereView?.cdsReceive(event.Data));
  htmlComponent.addEventListener("AtmosphereData", event => PhaseUI.atmosphereView?.receive(event.Data));
  htmlComponent.addEventListener("RadarGridMap", event => PhaseUI.gridView?.receive(event.Data));
  htmlComponent.addEventListener("RadarGridExport", event => PhaseUI.gridView?.exported(event.Data));
  htmlComponent.addEventListener("ReferenceData", event => PhaseUI.referenceView?.receive(event.Data));
  htmlComponent.addEventListener("UnwrapData", event => PhaseUI.unwrapView?.receive(event.Data));
  document.addEventListener("DOMContentLoaded", wireStaticControls, { once: true });
  if (document.readyState !== "loading") wireStaticControls();
  htmlComponent.sendEventToMATLAB("Ready", {});
  if (htmlComponent.Data) receiveState(htmlComponent.Data);
}

/** Attach handlers to the controls in index.html and create the maps (runs once). */
function wireStaticControls() {
  if (wireStaticControls.done) return;
  wireStaticControls.done = true;
  byId("load-button").addEventListener("click", () => send("Load", {}));
  byId("save-button").addEventListener("click", save);
  byId("banner-save").addEventListener("click", save);
  byId("start-button").addEventListener("click", start);
  byId("workdir").addEventListener("click", () => send("OpenWorkDir", {}));
  byId("open-error-log").addEventListener("click", () => send("OpenErrorLog", {}));
  byId("open-ts-picker").addEventListener("click", () => send("OpenTsPicker", payload()));
  byId("open-picker-from-run").addEventListener("click", () => {
    switchPage("ts");
    send("OpenTsPicker", payload());
  });
  byId("clear-log").addEventListener("click", () => { PhaseUI.logs = []; renderLogs(); });
  PhaseUI.areaMap = new PhaseQualityMap(byId("psi-map"), {
    onPolygonChanged: polygon => { PhaseUI.config.psi_polygon = polygon; markDirty(); updateAreaMessage(); },
    onTilesRequested: requests => send("MapTilesRequested", { requests }),
    onDrawingChanged: drawing => {
      byId("psi-draw").classList.toggle("hidden", drawing);
      byId("psi-finish").classList.toggle("hidden", !drawing);
    },
  });
  PhaseUI.qualityControls = new PhaseQualityControls(byId("psi-map-panel"), PhaseUI.areaMap);
  PhaseUI.gridView = new PhaseRadarGridView(send);
  PhaseUI.referenceView = new PhaseReferenceView(send);
  PhaseUI.unwrapView = new PhaseUnwrapView(send);
  PhaseUI.atmosphereView = new PhaseAtmosphereView(send);
  byId("psi-draw").addEventListener("click", () => PhaseUI.areaMap.startDrawing());
  byId("psi-finish").addEventListener("click", () => PhaseUI.areaMap.finishDrawing());
  byId("psi-clear").addEventListener("click", () => {
    PhaseUI.areaMap.cancelDrawing(); PhaseUI.config.psi_polygon = [];
    PhaseUI.areaMap.setPolygon([], false); markDirty(); updateAreaMessage();
  });
  byId("psi-fit").addEventListener("click", () => PhaseUI.areaMap.fitToFootprints());
  byId("psi-refresh").addEventListener("click", () => send("RefreshPsiMap", payload()));
  byId("previous-section").addEventListener("click", () => moveSection(-1));
  byId("next-section").addEventListener("click", () => moveSection(1));
}

/** Adopt a new state from MATLAB; reset run progress when a run starts. */
function receiveState(state) {
  if (!state || state.kind !== "state") return;
  const wasRunning = Boolean(PhaseUI.state?.running);
  const wasAtmosphereBusy = Boolean(PhaseUI.state?.atmosphereBusy);
  PhaseUI.state = state;
  PhaseUI.schema = state.schema || { groups: [], items: [] };
  PhaseUI.config = { ...(state.config || {}) };
  PhaseUI.localDirty = Boolean(state.dirty);
  PhaseUI.detected = new Set(asArray(state.detectedFields));
  PhaseUI.logs = asArray(state.logs);
  // An atmospheric comparison runs StaMPS too: its log starts like a run's.
  if ((!wasRunning && state.running) || (!wasAtmosphereBusy && state.atmosphereBusy)) {
    PhaseUI.liveRaw = "";
    PhaseUI.liveLines = [];
    PhaseUI.runStartedAt = Date.now();
    PhaseUI.runProgress = { percentage: 0, phase: "Preparing StaMPS", step: 0 };
    PhaseUI.progressLineCount = 0;
  }
  if (wasRunning && !state.running && state.status === "success") {
    PhaseUI.runProgress = { ...PhaseUI.runProgress, percentage: 100, phase: "StaMPS PSI completed" };
  }
  if (!findGroup(PhaseUI.active) && !["run", "ts", "grid", "reference", "unwrap"].includes(PhaseUI.active)) {
    PhaseUI.active = "project";
  }
  PhaseUI.gridView?.setState(state);
  PhaseUI.referenceView?.setState(state);
  PhaseUI.unwrapView?.setState(state);
  PhaseUI.atmosphereView?.setState(state);
  renderAll();
  syncLiveLogPolling();
}

/** Redraw every part of the interface from PhaseUI. */
function renderAll() {
  renderNavigation();
  renderPage();
  renderStatus();
  renderLogs();
  renderSummary();
  renderRunProgress();
  const pickerAvailable = Boolean(PhaseUI.state?.pickerAvailable && !PhaseUI.state?.running);
  byId("picker-ready").classList.toggle("hidden", !pickerAvailable);
  byId("open-ts-picker").disabled = !pickerAvailable;
  byId("picker-unavailable").classList.toggle("hidden", pickerAvailable);
  byId("workdir").textContent = PhaseUI.state?.workDir || "No processing folder";
  byId("version").textContent = `PHASE StaMPS ${PhaseUI.state?.version || ""}`.trim();
}

/** Sidebar: one entry per settings group, then the tools. */
function renderNavigation() {
  const nav = byId("navigation");
  nav.innerHTML = `<div class="nav-label">Configuration</div>`;
  PhaseUI.schema.groups.forEach((group, index) => {
    const button = document.createElement("button");
    button.type = "button";
    button.className = `nav-item${PhaseUI.active === group.id ? " active" : ""}`;
    button.innerHTML = `<span class="nav-index">${index + 1}</span><span class="nav-text">${escapeHtml(group.title)}</span>`;
    button.addEventListener("click", () => switchPage(group.id));
    nav.appendChild(button);
  });
  nav.insertAdjacentHTML("beforeend", `<div class="nav-label">Tools</div>`);
  nav.appendChild(toolNav("run", "⌁", "Run monitor"));
  nav.appendChild(toolNav("ts", "⌖", "TS Points"));
  nav.appendChild(toolNav("grid", "▦", "Radar grid & PS"));
  nav.appendChild(toolNav("unwrap", "≋", "Unwrapping check"));
  nav.appendChild(toolNav("reference", "◎", "Reference area"));
}

/** Sidebar button of a tool page. */
function toolNav(id, icon, title) {
  const button = document.createElement("button");
  button.type = "button";
  button.className = `nav-item${PhaseUI.active === id ? " active" : ""}`;
  button.innerHTML = `<span class="nav-index">${icon}</span><span class="nav-text">${title}</span>`;
  button.addEventListener("click", () => switchPage(id));
  return button;
}

/** Keep the edited values and show page ID. */
function switchPage(id) {
  collectVisibleForm();
  if (id !== "ts") send("CloseTsPicker", {});
  PhaseUI.active = id;
  renderNavigation();
  renderPage();
}

/** Show the active page: settings form, run monitor or one of the tool pages. */
function renderPage() {
  byId("atmosphere-panel").classList.add("hidden"); // shown below on the atmosphere group only
  ["form-page", "run-page", "ts-page", "grid-page", "reference-page", "unwrap-page"].forEach(id => byId(id).classList.remove("active"));
  if (PhaseUI.active === "grid") { byId("grid-page").classList.add("active"); PhaseUI.gridView?.show(); return; }
  if (PhaseUI.active === "reference") { byId("reference-page").classList.add("active"); PhaseUI.referenceView?.show(); return; }
  if (PhaseUI.active === "unwrap") { byId("unwrap-page").classList.add("active"); PhaseUI.unwrapView?.show(); return; }
  if (PhaseUI.active === "run") { byId("run-page").classList.add("active"); renderSummary(); return; }
  if (PhaseUI.active === "ts") { byId("ts-page").classList.add("active"); return; }
  byId("form-page").classList.add("active");
  const group = findGroup(PhaseUI.active) || PhaseUI.schema.groups[0];
  if (!group) return;
  byId("section-title").textContent = group.title;
  byId("section-subtitle").textContent = group.subtitle || "";
  const items = PhaseUI.schema.items.filter(item =>
    item.group === group.id && item.type !== "polygon" && isItemVisible(item)
  );
  byId("section-meta").textContent = `${items.length} controls`;
  const grid = byId("form-grid");
  grid.innerHTML = "";
  const areaControls = byId("area-controls"); areaControls.innerHTML = "";
  items.forEach(item => (item.type === "area" ? areaControls : grid).appendChild(createField(item)));
  renderAreaMap(group.id);
  // The Atmospheric correction group adds the areas map, the CDS setup and
  // the controlled comparison below its settings.
  byId("atmosphere-panel").classList.toggle("hidden", group.id !== "atmosphere");
  if (group.id === "atmosphere") {
    byId("form-page").insertBefore(byId("atmosphere-panel"), byId("form-page").querySelector(".page-controls"));
    PhaseUI.atmosphereView?.show();
  }
  const index = PhaseUI.schema.groups.findIndex(candidate => candidate.id === group.id);
  byId("previous-section").disabled = index <= 0;
  byId("next-section").disabled = index >= PhaseUI.schema.groups.length - 1;
}

/** Form control for a schema item; detected values are highlighted. */
function createField(item) {
  const wrapper = document.createElement("div");
  wrapper.className = `field${["path", "area"].includes(item.type) ? " full" : ""}${PhaseUI.detected.has(item.id) ? " detected" : ""}`;
  wrapper.dataset.field = item.id;
  const heading = document.createElement("div");
  heading.className = "field-label-row";
  heading.innerHTML = `<label for="field-${item.id}">${escapeHtml(item.label)}</label>${item.unit ? `<span class="unit">${escapeHtml(item.unit)}</span>` : ""}`;
  wrapper.appendChild(heading);

  let control;
  if (item.type === "area") {
    const row = document.createElement("div"); row.className = "psi-area-switch";
    [["full", "Use full preprocessing area"], ["subarea", "Select sub-area on map"]].forEach(([value,label]) => {
      const button = document.createElement("button"); button.type = "button";
      button.className = `button secondary${PhaseUI.config.psi_area_mode === value ? " selected" : ""}`;
      button.textContent = label; button.setAttribute("aria-pressed", PhaseUI.config.psi_area_mode === value);
      button.addEventListener("click", () => {
        if (PhaseUI.state?.running) return;
        collectVisibleForm(); PhaseUI.config.psi_area_mode = value; markDirty(); renderPage();
      }); row.appendChild(button);
    });
    wrapper.appendChild(row);
    const help = document.createElement("p"); help.className = "field-help"; help.textContent = item.help;
    wrapper.appendChild(help); return wrapper;
  } else if (item.type === "choice") {
    control = document.createElement("select");
    asArray(item.options).forEach(option => {
      const element = document.createElement("option");
      element.value = String(option);
      element.textContent = item.id === "export_atmosphere"
        ? (option === "corrected" ? "Corrected (TRAIN or Step 8)" : "Standard (v-do)")
        : (item.id === "tropo_method" ? (TROPO_METHOD_LABELS[option] || String(option)) : String(option));
      control.appendChild(element);
    });
    control.value = textValue(PhaseUI.config[item.id]);
  } else if (item.type === "toggle") {
    const switchWrap = document.createElement("div");
    switchWrap.className = "switch-wrap";
    switchWrap.innerHTML = `<label class="switch"><input id="field-${item.id}" type="checkbox"><span class="switch-slider"></span></label><span class="switch-state"></span>`;
    control = switchWrap.querySelector("input");
    control.checked = Boolean(PhaseUI.config[item.id]);
    updateSwitchState(switchWrap, control.checked);
    control.addEventListener("change", () => updateSwitchState(switchWrap, control.checked));
    wrapper.appendChild(switchWrap);
  } else {
    control = document.createElement("input");
    if (item.id === "master_date") {
      control.type = "date";
      control.value = dateInputValue(PhaseUI.config[item.id]);
    } else if (item.id === "weed_standard_dev") {
      control.type = "number";
      control.min = "0";
      control.max = "100";
      control.step = "0.01";
      control.value = Number(PhaseUI.config[item.id]).toFixed(2);
    } else {
      control.type = item.type === "date" ? "date" : "text";
      control.value = textValue(PhaseUI.config[item.id]);
    }
    control.spellcheck = false;
  }
  control.id = `field-${item.id}`;
  control.dataset.configField = item.id;
  control.addEventListener("input", markDirty);
  control.addEventListener("change", () => {
    markDirty();
    if (["select_method", "tropo_method", "train_enabled"].includes(item.id)) renderPage();
  });

  if (item.type === "path") {
    const row = document.createElement("div");
    row.className = "path-control";
    row.appendChild(control);
    const browse = document.createElement("button");
    browse.type = "button"; browse.className = "browse-button"; browse.textContent = "Browse…";
    browse.addEventListener("click", () => { collectVisibleForm(); send("Browse", { ...payload(), field: item.id }); });
    row.appendChild(browse); wrapper.appendChild(row);
  } else if (item.type !== "toggle") {
    wrapper.appendChild(control);
  }
  const help = document.createElement("div");
  help.className = "field-help"; help.textContent = item.help || " "; wrapper.appendChild(help);
  return wrapper;
}

/** Enabled/Disabled label of a switch. */
function updateSwitchState(wrapper, checked) {
  wrapper.querySelector(".switch-state").textContent = checked ? "Enabled" : "Disabled";
}

/** Copy the visible form values into PhaseUI.config. */
function collectVisibleForm() {
  document.querySelectorAll("[data-config-field]").forEach(control => {
    let value = control.type === "checkbox" ? control.checked : control.value;
    if (control.dataset.configField === "master_date") value = compactDate(value);
    PhaseUI.config[control.dataset.configField] = value;
  });
}

/** Record a local edit and refresh status, navigation and summary. */
function markDirty() {
  collectVisibleForm();
  PhaseUI.localDirty = true;
  renderStatus();
  renderNavigation();
  renderSummary();
}

/** Hide the random-selection field that does not apply to the selection method. */
function isItemVisible(item) {
  if (item.id === "era5_cache") return PhaseUI.config.tropo_method === "a_era5";
  if (item.id === "percent_rand") {
    return textValue(PhaseUI.config.select_method).toUpperCase() !== "DENSITY";
  }
  if (item.id === "density_rand") {
    return textValue(PhaseUI.config.select_method).toUpperCase() === "DENSITY";
  }
  return true;
}

/** Status indicator and button states. */
function renderStatus() {
  const status = PhaseUI.state?.status || "idle";
  const detail = PhaseUI.state?.statusDetail || "Ready";
  const dirty = PhaseUI.localDirty;
  byId("status-dot").className = `status-dot ${status}`;
  byId("status-title").textContent = dirty && status !== "running" ? "Unsaved" : status;
  byId("status-detail").textContent = dirty && status !== "running" ? "Changes will be saved on Start" : detail;
  byId("dirty-banner").classList.toggle("hidden", !dirty || PhaseUI.state?.running);
  byId("start-button").disabled = Boolean(PhaseUI.state?.running || PhaseUI.state?.atmosphereBusy);
  byId("save-button").disabled = PhaseUI.state?.running || PhaseUI.state?.atmosphereBusy;
  byId("load-button").disabled = PhaseUI.state?.running || PhaseUI.state?.atmosphereBusy;
  const first = Number(PhaseUI.config.stamps_first_step || 1);
  const last = Number(PhaseUI.config.stamps_last_step || 7);
  const width = Math.max(0, Math.min(100, ((last - first + 1) / 8) * 100));
  const left = Math.max(0, Math.min(100, ((first - 1) / 8) * 100));
  byId("range-progress").style.width = `${width}%`;
  byId("range-progress").style.marginLeft = `${left}%`;
  byId("range-label").textContent = `StaMPS steps ${first} → ${last}`;
}

/** Run summary: steps, tropospheric correction and exported output. */
function renderSummary() {
  byId("summary-first").textContent = textValue(PhaseUI.config.stamps_first_step) || "—";
  byId("summary-last").textContent = textValue(PhaseUI.config.stamps_last_step) || "—";
  byId("summary-tropo").textContent = PhaseUI.config.train_enabled && PhaseUI.config.subtr_tropo === "y" ? PhaseUI.config.tropo_method : "Not applied";
  let output = PhaseUI.config.ph_output || "—";
  if (output === "unwrapped") {
    const corrected = PhaseUI.config.export_atmosphere === "corrected";
    output += corrected && PhaseUI.config.train_enabled && PhaseUI.config.subtr_tropo === "y" ? " · v-dao (TRAIN)"
      : corrected && PhaseUI.config.stamps_last_step === "8" ? " · v-dso (Step 8)" : " · v-do (standard)";
  }
  byId("summary-output").textContent = output;
}

/** Add one log line to the console and update the progress. */
function appendLog(entry) {
  if (!entry) return;
  PhaseUI.logs.push(entry);
  updateProgressFromLine(entry.message || "");
  const consoleNode = byId("console");
  if (consoleNode) { consoleNode.appendChild(logElement(entry)); consoleNode.scrollTop = consoleNode.scrollHeight; updateLogCount(); }
}

/** Rebuild the console from the live MATLAB diary, or from the app log. */
function renderLogs() {
  const consoleNode = byId("console");
  consoleNode.innerHTML = "";
  const entries = PhaseUI.liveLines.length ? PhaseUI.liveLines : PhaseUI.logs;
  entries.forEach(entry => consoleNode.appendChild(logElement(entry)));
  consoleNode.scrollTop = consoleNode.scrollHeight;
  updateLogCount(entries.length);
}

/** Console line, coloured as error, success or step heading. */
function logElement(entry) {
  const line = document.createElement("div");
  line.className = "log-line";
  const message = typeof entry === "string" ? entry : (entry.message || "");
  const time = typeof entry === "string" ? "" : (entry.time || "");
  let kind = "";
  if (/error|failed|missing/i.test(message)) kind = "error";
  else if (/finished|completed|success/i.test(message)) kind = "success";
  else if (/---+.*step/i.test(message)) kind = "step";
  line.innerHTML = `<span class="log-time">${escapeHtml(time)}</span><span class="log-message ${kind}">${escapeHtml(message)}</span>`;
  return line;
}

/** Number of console lines. */
function updateLogCount(count = null) {
  const value = count === null
    ? (PhaseUI.liveLines.length ? PhaseUI.liveLines.length : PhaseUI.logs.length)
    : count;
  byId("log-count").textContent = `${value} line${value === 1 ? "" : "s"}`;
}

/** Poll the MATLAB diary every 500 ms while running; read it once more at the end. */
function syncLiveLogPolling() {
  const url = PhaseUI.state?.liveLogUrl;
  if (!url) return;
  if (PhaseUI.state?.running || PhaseUI.state?.atmosphereBusy) {
    if (!PhaseUI.liveTimer) {
      pollLiveLog();
      PhaseUI.liveTimer = window.setInterval(pollLiveLog, 500);
    }
  } else {
    if (PhaseUI.liveTimer) {
      window.clearInterval(PhaseUI.liveTimer);
      PhaseUI.liveTimer = null;
    }
    pollLiveLog();
    window.setTimeout(pollLiveLog, 350);
  }
}

/** Fetch the diary file and parse any new lines for progress. */
async function pollLiveLog() {
  const url = PhaseUI.state?.liveLogUrl;
  if (!url) return;
  try {
    const separator = url.includes("?") ? "&" : "?";
    const response = await fetch(`${url}${separator}v=${Date.now()}`, { cache: "no-store" });
    if (!response.ok) return;
    const raw = await response.text();
    if (raw === PhaseUI.liveRaw) return;
    PhaseUI.liveRaw = raw;
    PhaseUI.liveLines = raw
      .replace(/\u001b\[[0-9;]*m/g, "")
      .split(/\r?\n/)
      .map(line => line.trimEnd())
      .filter(line => line.trim().length > 0);
    if (PhaseUI.liveLines.length < PhaseUI.progressLineCount) PhaseUI.progressLineCount = 0;
    PhaseUI.liveLines.slice(PhaseUI.progressLineCount).forEach(updateProgressFromLine);
    PhaseUI.progressLineCount = PhaseUI.liveLines.length;
    renderLogs();
    renderRunProgress();
  } catch (_) {
    // The diary file is created when processing begins; an initial 404 is normal.
  }
}

/** Advance the progress bar from a StaMPS log line (steps, patches, export). */
function updateProgressFromLine(line) {
  const progress = PhaseUI.runProgress;
  const first = Number(PhaseUI.config.stamps_first_step || 1);
  const last = PhaseUI.config.ph_output === "wrapped" ? 5 : Number(PhaseUI.config.stamps_last_step || 7);
  const steps = Math.max(1,last-first+1);
  if (/STEP 1: Data preparation started/i.test(line)) {
    progress.phase = "Preparing StaMPS patches";
    progress.percentage = Math.max(progress.percentage,2);
  } else if (/STEP 1: Data preparation finished/i.test(line)) {
    progress.phase = "StaMPS patches ready";
    progress.percentage = Math.max(progress.percentage,12);
  } else if (/STEP 2: StaMPS processing started/i.test(line)) {
    progress.phase = "Running StaMPS PSI";
    progress.percentage = Math.max(progress.percentage,12);
  } else if (/STEP 2: StaMPS processing finished/i.test(line)) {
    progress.phase = "StaMPS PSI finished; preparing export";
    progress.percentage = Math.max(progress.percentage,88);
  } else if (/STEP 3: (?:Displacement time series|Wrapped phase) export started/i.test(line)) {
    progress.phase = PhaseUI.config.ph_output === "wrapped" ? "Exporting wrapped phase (radians)" : "Exporting displacement time series";
    progress.percentage = Math.max(progress.percentage,90);
  } else if (/STEP 3: (?:Displacement time series|Wrapped phase) export finished/i.test(line)) {
    progress.phase = "Publishing CSV and XLSX results";
    progress.percentage = Math.max(progress.percentage,98);
  } else if (!/preflight|STEP [123]:/i.test(line)) {
    const step = line.match(/\bStep\s+([1-8])\b/i);
    if (step) {
      const number = Number(step[1]);
      if (number >= first && number <= last) {
        progress.step = number;
        progress.phase = `Step ${number} of ${last} · ${stampsStepLabel(number)}`;
        progress.percentage = Math.max(progress.percentage,12 + 76*(number-first)/steps);
      }
    }
    const patch = line.match(/\b(?:Directory is|Processing)\s+PATCH[_-]?(\d+)\b/i);
    if (patch && progress.step) {
      const index = Number(patch[1]);
      const total = Math.max(index,Number(PhaseUI.state?.patchCount || 0));
      progress.phase = `Step ${progress.step} · ${stampsStepLabel(progress.step)} · patch ${index}${total ? ` of ${total}` : ""}`;
      progress.percentage = Math.max(progress.percentage,
        12 + 76*((progress.step-first) + Math.min(index/Math.max(1,total),.99))/steps);
    }
  }
  renderRunProgress();
}

/** Name of StaMPS step 1-8. */
function stampsStepLabel(step) {
  return ["","Load data","Estimate phase noise","Select PS","Weed PS",
    "Merge and correct phase","Unwrap phase","Estimate DEM error","Filter correlated noise"][step] || "Processing";
}

/** Progress bar, phase and elapsed time. */
function renderRunProgress() {
  const progress = PhaseUI.runProgress;
  const percentage = Math.max(0,Math.min(100,Number(progress.percentage || 0)));
  byId("processing-progress-bar").style.width = `${percentage}%`;
  byId("processing-progress-percent").textContent = `${Math.round(percentage)}%`;
  byId("processing-progress-phase").textContent = progress.phase || "Ready";
  const seconds = PhaseUI.runStartedAt ? Math.max(0,Math.floor((Date.now()-PhaseUI.runStartedAt)/1000)) : 0;
  byId("processing-elapsed").textContent = `${Math.floor(seconds/60)}m ${String(seconds%60).padStart(2,"0")}s`;
}

/** Send the settings to MATLAB for saving (not while drawing the PSI area). */
function save() { if (!areaDrawingFinished()) return; collectVisibleForm(); send("Save", payload()); }
/** Send the settings and start StaMPS; show the run monitor. */
function start() { if (!areaDrawingFinished()) return; collectVisibleForm(); PhaseUI.active = "run"; renderNavigation(); renderPage(); send("Start", payload()); }
/** Settings payload sent to MATLAB. */
function payload() { return { config: { ...PhaseUI.config } }; }
/** Send event NAME with DATA to MATLAB. */
function send(name, data) {
  if (!PhaseUI.bridge) { toast("MATLAB bridge is not connected."); return; }
  PhaseUI.bridge.sendEventToMATLAB(name, data || {});
}

/** Go to the previous (-1) or next (+1) settings group. */
function moveSection(delta) {
  collectVisibleForm();
  const groups = PhaseUI.schema.groups;
  const index = groups.findIndex(group => group.id === PhaseUI.active);
  const next = groups[index + delta];
  if (next) switchPage(next.id);
}

/** Settings group with identifier ID. */
function findGroup(id) { return PhaseUI.schema.groups.find(group => group.id === id); }
/** document.getElementById shorthand. */
function byId(id) { return document.getElementById(id); }
/** VALUE as an array (MATLAB sends single structs unwrapped). */
function asArray(value) { if (!value) return []; return Array.isArray(value) ? value : [value]; }
/** VALUE as text; null and undefined become "". */
function textValue(value) { return value === null || value === undefined ? "" : String(value); }
/** YYYYMMDD as the YYYY-MM-DD value of a date input. */
function dateInputValue(value) {
  const compact = textValue(value).replace(/[^0-9]/g, "");
  return /^\d{8}$/.test(compact)
    ? `${compact.slice(0, 4)}-${compact.slice(4, 6)}-${compact.slice(6, 8)}`
    : "";
}
/** Date without separators (YYYYMMDD). */
function compactDate(value) { return textValue(value).replace(/[^0-9]/g, ""); }
/**
 * VALUE as HTML-escaped text.
 * Note: this global replaces the homonymous helper of map.js, loaded earlier.
 */
function escapeHtml(value) { const node = document.createElement("div"); node.textContent = textValue(value); return node.innerHTML; }
/** Show a short notification. */
function toast(message) {
  const node = document.createElement("div"); node.className = "toast"; node.textContent = message;
  byId("toast-stack").appendChild(node); setTimeout(() => node.remove(), 3600);
}

/** Show uncaught interface errors in the error banner. */
window.addEventListener("error", event => {
  const banner = byId("error-banner");
  if (!banner) return;
  banner.textContent = `Interface error: ${event.message}`; banner.classList.remove("hidden");
});

/** PSI sub-area map on the project page, refreshed when the dataset changes. */
function renderAreaMap(group) {
  byId("psi-map").style.pointerEvents = PhaseUI.state?.running ? "none" : "";
  const shown = group === "project" && PhaseUI.config.psi_area_mode === "subarea";
  byId("psi-map-panel").classList.toggle("hidden", !shown);
  if (!shown) { PhaseUI.areaMap?.cancelDrawing(); return; }
  PhaseUI.areaMap?.setPolygon(PhaseUI.config.psi_polygon || [], false);
  ["psi-draw", "psi-finish", "psi-clear", "psi-refresh"].forEach(id => byId(id).disabled = Boolean(PhaseUI.state?.running));
  const source = `${PhaseUI.config.project_path}|${PhaseUI.config.master_date}`;
  if (PhaseUI.areaMapSource !== source) {
    PhaseUI.areaMapSource = source; send("RefreshPsiMap", payload());
  }
  requestAnimationFrame(() => PhaseUI.areaMap?.render()); updateAreaMessage();
}
/** Explain the state of the PSI sub-area selection. */
function updateAreaMessage() {
  const count = (PhaseUI.config.psi_polygon || []).length;
  const message = PhaseUI.state?.psiMap?.message || "Refresh coverage if the SNAP dataset changed.";
  byId("psi-map-message").textContent = `${count >= 4 ? "Polygon selected. Start prepares a separate PSI dataset." : "Draw a polygon before starting sub-area processing."} ${message}`;
}

/** False (with a notice) while a PSI polygon is still being drawn. */
function areaDrawingFinished() {
  if (PhaseUI.atmosphereView?.map.drawing) { toast("Finish or cancel the atmospheric area polygon before saving or starting."); return false; }
  if (PhaseUI.areaMap?.drawing) { toast("Finish or cancel the PSI polygon before saving or starting."); return false; }
  return true;
}
