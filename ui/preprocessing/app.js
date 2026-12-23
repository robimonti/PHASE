"use strict";

/** State of the Preprocessing interface (uihtml front end of phase_preprocessing.App). */
const PhaseUI = {
  bridge: null,
  state: null,
  config: {},
  schema: { groups: [], items: [] },
  active: "images",
  localDirty: false,
  logs: [],
  aoiMap: null,
  downloadMap: null,
  qualityMap: null,
  qualityControls: null,
  downloaderOpen: false,
  selectedAsfNames: new Set(),
  selectedUpdateNames: new Set(),
  runProgress: {
    percentage: 0, phase: "Ready", elapsedSeconds: 0,
    etaSeconds: NaN, startedAt: "", indeterminate: false,
  },
  runClock: null,
  runReached: 0,
  monitor: null,
  asfResultSignature: "",
  updateResultSignature: "",
  asfSortKey: "date",
  asfSortDirection: "asc",
  updateSortKey: "date",
  updateSortDirection: "asc",
};

/** uihtml entry point: connect the MATLAB bridge and request the first state. */
function setup(htmlComponent) {
  PhaseUI.bridge = htmlComponent;
  htmlComponent.addEventListener("SaveForRestart", event => {
    collectVisibleForm();
    send("SaveForRestart", { ...payload(), requestId: event.Data.requestId, dirty: Boolean(PhaseUI.localDirty) });
  });
  htmlComponent.addEventListener("DataChanged", () => receiveState(htmlComponent.Data));
  htmlComponent.addEventListener("PhaseLog", event => appendLog(event.Data));
  htmlComponent.addEventListener("PhaseRunProgress", event => receiveRunProgress(event.Data));
  htmlComponent.addEventListener("ShowPage", event => switchPage(event.Data.id));
  htmlComponent.addEventListener("MapTilesReady", event => handleMapTilesReady(event.Data));
  document.addEventListener("DOMContentLoaded", wireStaticControls, { once: true });
  if (document.readyState !== "loading") wireStaticControls();
  htmlComponent.sendEventToMATLAB("Ready", {});
  if (htmlComponent.Data) receiveState(htmlComponent.Data);
}

/** Attach handlers to the controls defined in index.html (runs once). */
function wireStaticControls() {
  if (wireStaticControls.done) return;
  wireStaticControls.done = true;
  byId("move-next").addEventListener("click", () => send("MoveToNext", {}));
  listen("load-button", "click", () => send("Load", {}));
  listen("save-button", "click", save);
  listen("banner-save", "click", save);
  listen("start-button", "click", start);
  listen("stop-button", "click", () => send("Stop", {}));
  listen("workdir", "click", () => send("OpenWorkDir", {}));
  bindTracks();
  listen("quality-fit", "click", () => PhaseUI.qualityMap?.fitToFootprints());
  listen("build-quality", "click", () => send("BuildQuality", {}));
  listen("open-quality-folder", "click", () => send("OpenQualityFolder", {}));
  PhaseUI.qualityMap = new PhaseQualityMap(byId("quality-map"), { onTilesRequested: requestMapTiles });
  PhaseUI.qualityControls = new PhaseQualityControls(byId("quality-panel"), PhaseUI.qualityMap);
  CskMasterPanel.init(requestMapTiles);
  listen("csk-baselines-button", "click", () => { collectVisibleForm(); send("CskBaselines", payload()); });
  listen("clear-log", "click", () => { PhaseUI.logs = []; renderLogs(); });
  listen("previous-section", "click", () => moveSection(-1));
  listen("next-section", "click", () => moveSection(1));
  listen("open-downloader", "click", () => toggleDownloader(true));
  listen("close-downloader", "click", () => toggleDownloader(false));
  listen("open-update", "click", () => switchPage("update"));
  listen("import-images", "click", () => { collectVisibleForm(); send("ImportImages", payload()); });
  listen("open-slaves-folder", "click", () => { collectVisibleForm(); send("OpenSlavesFolder", payload()); });
  listen("refresh-slaves", "click", () => send("RefreshSlaves", {}));

  PhaseUI.aoiMap = new PhaseMap(byId("aoi-map"), {
    onPolygonChanged: handleMapPolygon,
    onTilesRequested: requestMapTiles,
    onDrawingChanged: drawing => {
      byId("map-draw").classList.toggle("hidden", drawing);
      byId("map-finish").classList.toggle("hidden", !drawing);
    },
  });
  listen("import-project-aoi", "click", () => send("ImportProjectAoi", {config: {...PhaseUI.config}}));
  listen("map-draw", "click", () => PhaseUI.aoiMap.startDrawing());
  listen("map-finish", "click", () => PhaseUI.aoiMap.finishDrawing());
  listen("map-clear", "click", resetMapAoi);
  listen("map-fit", "click", () => PhaseUI.aoiMap.fitToFootprints());
  listen("map-refresh", "click", () => send("RefreshMap", {}));

  PhaseUI.downloadMap = new PhaseMap(byId("download-map"), {
    onPolygonChanged: handleDownloadPolygon,
    onTilesRequested: requestMapTiles,
    onDrawingChanged: drawing => {
      byId("download-map-draw").classList.toggle("hidden", drawing);
      byId("download-map-finish").classList.toggle("hidden", !drawing);
    },
  });
  listen("download-map-draw", "click", () => PhaseUI.downloadMap.startDrawing());
  listen("download-map-finish", "click", () => PhaseUI.downloadMap.finishDrawing());
  listen("download-map-fit", "click", () => PhaseUI.downloadMap.fitToFootprints());
  listen("download-use-processing-aoi", "click", useProcessingAoiForDownload);
  listen("reset-asf-filters", "click", resetAsfFilters);
  listen("search-asf", "click", searchAsf);
  listen("earthdata-login", "click", () => loginEarthdata("earthdata"));
  listen("earthdata-password", "keydown", event => { if (event.key === "Enter") loginEarthdata("earthdata"); });
  listen("earthdata-logout", "click", () => send("DownloadLogout", {}));
  listen("asf-select-all", "change", event => selectAllAsf(event.target.checked));
  listen("download-selected", "click", downloadSelectedAsf);
  listen("asf-sort-key", "change", event => {
    PhaseUI.asfSortKey = event.target.value;
    renderDownloader();
  });
  listen("asf-sort-direction", "click", () => {
    PhaseUI.asfSortDirection = PhaseUI.asfSortDirection === "asc" ? "desc" : "asc";
    renderDownloader();
  });
  listen("stop-download-transfer", "click", () => send("StopDownload", {}));
  listen("retry-download-transfer", "click", () => send("RetryDownload", {}));
  listen("refresh-update", "click", () => send("RefreshUpdate", {}));
  listen("search-update", "click", searchUpdate);
  listen("update-import", "click", () => { collectVisibleForm(); send("ImportImages", payload()); });
  listen("update-open-folder", "click", () => { collectVisibleForm(); send("OpenSlavesFolder", payload()); });
  listen("update-login", "click", () => loginEarthdata("update"));
  listen("update-password", "keydown", event => { if (event.key === "Enter") loginEarthdata("update"); });
  listen("start-update", "click", () => startUpdate(false));
  listen("update-notice-action", "click", runUpdateNotice);
  listen("update-select-all", "change", event => selectAllUpdate(event.target.checked));
  listen("download-update", "click", downloadSelectedUpdate);
  listen("update-sort-key", "change", event => {
    PhaseUI.updateSortKey = event.target.value;
    renderUpdate();
  });
  listen("update-sort-direction", "click", () => {
    PhaseUI.updateSortDirection = PhaseUI.updateSortDirection === "asc" ? "desc" : "asc";
    renderUpdate();
  });
  listen("stop-update-transfer", "click", () => send("StopDownload", {}));
  listen("retry-update-transfer", "click", () => send("RetryDownload", {}));
  document.querySelectorAll(".filter-disclosure").forEach(disclosure => {
    disclosure.addEventListener("toggle", () => {
      window.setTimeout(() => PhaseUI.downloadMap?.queueRender(), 30);
    });
  });
  if (!PhaseUI.runClock) {
    PhaseUI.runClock = window.setInterval(tickRunClock, 1000);
  }
}

/** Ask MATLAB to download missing basemap tiles. */
function requestMapTiles(requests) {
  if (requests?.length) send("MapTilesRequested", { requests });
}

/** Reload the tiles MATLAB has cached, on every map. */
function handleMapTilesReady(data) {
  const keys = asArray(data?.keys);
  PhaseUI.aoiMap?.retryTiles(keys);
  PhaseUI.downloadMap?.retryTiles(keys);
  PhaseUI.qualityMap?.retryTiles(keys);
  CskMasterPanel.map?.retryTiles(keys);
  if (Number(data?.failedCount || 0) > 0 && !keys.length) {
    toast("Satellite background unavailable; the PHASE vector map remains active.");
  }
}

/** Adopt a new state from MATLAB and redraw everything. */
function receiveState(state) {
  if (!state || state.kind !== "state") return;
  if (state.workDir !== PhaseUI.state?.workDir) PhaseUI.runReached = 0;
  if (PhaseUI.state?.status !== "running" && state.status === "running") PhaseUI.runReached = 0;
  PhaseUI.state = state;
  PhaseUI.schema = state.schema || { groups: [], items: [] };
  PhaseUI.config = { ...(state.config || {}) };
  PhaseUI.localDirty = Boolean(state.dirty);
  PhaseUI.logs = asArray(state.logs);
  PhaseUI.runProgress = { ...PhaseUI.runProgress, ...(state.runProgress || {}) };
  if (!findGroup(PhaseUI.active) && !["run", "quality", "update"].includes(PhaseUI.active)) PhaseUI.active = "images";
  renderAll();
}

/** Redraw every part of the interface from PhaseUI. */
function renderAll() {
  renderNavigation();
  renderPage();
  renderStatus();
  renderLogs();
  renderSummary();
  renderRunProgress();
  renderMap();
  byId("workdir").textContent = PhaseUI.state?.workDir || "No preprocessing folder";
  renderTracks();
  byId("version").textContent = `PHASE Preprocessing ${PhaseUI.state?.version || ""}`.trim();
}

/** Sidebar: one entry per settings group, then the tools. */
function renderNavigation() {
  const nav = byId("navigation");
  nav.innerHTML = `<div class="nav-label">Preprocessing</div>`;
  PhaseUI.schema.groups.forEach((group, index) => {
    const button = document.createElement("button");
    button.type = "button";
    button.className = `nav-item${PhaseUI.active === group.id ? " active" : ""}`;
    button.innerHTML = `<span class="nav-index">${index + 1}</span><span class="nav-text">${escapeHtml(group.title)}</span>`;
    button.addEventListener("click", () => switchPage(group.id));
    nav.appendChild(button);
  });
  nav.insertAdjacentHTML("beforeend", `<div class="nav-label">Tools</div>`);
  if (constellationCode() === "SEN") nav.appendChild(toolNav("update", "+", "Update stack"));
  nav.appendChild(toolNav("run", "⌁", "Run monitor"));
  nav.appendChild(toolNav("quality", "◈", "PSI suitability"));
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
  PhaseUI.active = id;
  renderNavigation();
  renderPage();
}

/** Show the active page: settings group form, run monitor or quality map. */
function renderPage() {
  ["form-page", "run-page", "quality-page", "update-page"].forEach(id => byId(id).classList.remove("active"));
  if (PhaseUI.active === "quality") {
    byId("quality-page").classList.add("active"); renderQuality(); return;
  }
  byId("start-button").classList.toggle("hidden", PhaseUI.active === "update");
  // Only the visible page holds form controls: collectVisibleForm reads them all.
  if (PhaseUI.active !== "update") byId("update-editable").innerHTML = "";
  if (PhaseUI.active === "update") { byId("form-grid").innerHTML = ""; byId("update-page").classList.add("active"); renderUpdate(); renderTransfer(); return; }
  if (PhaseUI.active === "run") { byId("run-page").classList.add("active"); renderSummary(); return; }
  byId("form-page").classList.add("active");
  const group = findGroup(PhaseUI.active) || PhaseUI.schema.groups[0];
  if (!group) return;
  byId("section-title").textContent = group.title;
  byId("section-subtitle").textContent = group.subtitle || "";
  const code = constellationCode();
  const items = PhaseUI.schema.items.filter(item => item.group === group.id && (!item.appliesTo || item.appliesTo === "both" || item.appliesTo === code));
  byId("section-meta").textContent = `${items.length} controls`;
  const grid = byId("form-grid");
  grid.innerHTML = "";
  items.forEach(item => grid.appendChild(createField(item)));
  applyFieldDependencies();
  updateResumeWarning();
  byId("images-panel").classList.toggle("hidden", group.id !== "images");
  byId("aoi-map-panel").classList.toggle("hidden", group.id !== "aoi");
  if (group.id === "images") renderImagesPanel();
  if (group.id === "aoi") renderMap();
  CskMasterPanel.render();
  const index = PhaseUI.schema.groups.findIndex(candidate => candidate.id === group.id);
  byId("previous-section").disabled = index <= 0;
  byId("next-section").disabled = index >= PhaseUI.schema.groups.length - 1;
}

/** Form control for a schema item: choice, toggle, date, path or input box. */
function createField(item) {
  const wrapper = document.createElement("div");
  const pairedDemPath = ["dem_file", "dem_file_coreg"].includes(item.id);
  const fullWidth = ["first_step", "num_gcp"].includes(item.id)
    || (item.type === "path" && !pairedDemPath);
  wrapper.className = `field${fullWidth ? " full" : ""}`;
  wrapper.dataset.field = item.id;
  const heading = document.createElement("div");
  heading.className = "field-label-row";
  heading.innerHTML = `<label for="field-${item.id}">${escapeHtml(item.label)}</label>${item.unit ? `<span class="unit">${escapeHtml(item.unit)}</span>` : ""}`;
  wrapper.appendChild(heading);

  let control;
  if (item.type === "choice") {
    control = document.createElement("select");
    asArray(item.options).forEach(option => {
      const element = document.createElement("option");
      const label = String(option);
      element.value = item.id === "first_step" ? label.split(/[—-]/)[0].trim() : label;
      element.textContent = label;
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
  } else if (item.type === "date") {
    control = document.createElement("input");
    control.type = "date";
    control.value = toIsoDate(PhaseUI.config[item.id]);
  } else {
    control = document.createElement("input");
    control.type = "text";
    control.value = textValue(PhaseUI.config[item.id]);
    control.spellcheck = false;
  }
  control.id = `field-${item.id}`;
  control.dataset.configField = item.id;
  control.addEventListener("input", markDirty);
  control.addEventListener("change", () => {
    markDirty();
    applyFieldDependencies();
    if (item.id === "constellation") renderPage();
  });

  if (item.type === "path") {
    const row = document.createElement("div");
    row.className = "path-control";
    if (!control.placeholder) control.placeholder = "Not set";
    row.appendChild(control);
    const browse = document.createElement("button");
    browse.type = "button"; browse.className = "browse-button"; browse.textContent = "Browse…";
    browse.addEventListener("click", () => { collectVisibleForm(); send("Browse", { ...payload(), field: item.id }); });
    row.appendChild(browse); wrapper.appendChild(row);
  } else if (item.type !== "toggle") {
    if (item.id === "master_date") {
      const dateControls = document.createElement("div");
      dateControls.className = "master-date-control";
      dateControls.appendChild(control);
      const available = availableMasterDates();
      if (available.length) {
        const selector = document.createElement("select");
        selector.id = "available-master-dates";
        selector.setAttribute("aria-label", "Available acquisition dates");
        selector.innerHTML = '<option value="">Choose a date from imported images…</option>';
        available.forEach(date => {
          const option = document.createElement("option");
          option.value = date; option.textContent = date;
          selector.appendChild(option);
        });
        selector.value = available.includes(control.value) ? control.value : "";
        selector.addEventListener("change", () => {
          if (!selector.value) return;
          control.value = selector.value;
          control.dispatchEvent(new Event("change", { bubbles: true }));
        });
        dateControls.appendChild(selector);
      }
      const hint = document.createElement("small");
      hint.textContent = available.length
        ? "Available dates come from the imported images. You can also use the calendar."
        : "Import images to see available acquisition dates here.";
      dateControls.appendChild(hint);
      wrapper.appendChild(dateControls);
    } else {
      wrapper.appendChild(control);
    }
  }
  const help = document.createElement("div");
  help.className = "field-help"; help.textContent = item.help || " "; wrapper.appendChild(help);
  return wrapper;
}

/** Enabled/Disabled label of a switch. */
function updateSwitchState(wrapper, checked) {
  wrapper.querySelector(".switch-state").textContent = checked ? "Enabled" : "Disabled";
}

/** YYYYMMDD (any separators) as YYYY-MM-DD, or "". */
function toIsoDate(value) {
  const digits = String(value || "").replace(/[^0-9]/g, "");
  return /^\d{8}$/.test(digits)
    ? `${digits.slice(0,4)}-${digits.slice(4,6)}-${digits.slice(6,8)}` : "";
}

/** Sorted dates of the imported images of the current constellation. */
function availableMasterDates() {
  const isSEN = constellationCode() === "SEN";
  return [...new Set(asArray(PhaseUI.state?.slaves)
    .filter(file => isSEN ? file.type === "Sentinel-1" : ["CSK", "CSG"].includes(file.type))
    .map(file => String(file.date || ""))
    .filter(date => /^\d{4}-\d{2}-\d{2}$/.test(date)))].sort();
}

/** Copy the visible form values into PhaseUI.config. */
function collectVisibleForm() {
  document.querySelectorAll("[data-config-field]").forEach(control => {
    const value = control.type === "checkbox" ? control.checked : control.value;
    PhaseUI.config[control.dataset.configField] = control.dataset.configField === "master_date"
      ? String(value).replace(/[^0-9]/g, "") : value;
  });
  applyAutomaticEpsg();
}

/** Record a local edit and refresh the dependent controls. */
function markDirty() {
  collectVisibleForm();
  applyFieldDependencies();
  PhaseUI.localDirty = true;
  renderStatus(); renderNavigation(); renderSummary();
}

/** Enable or disable fields that depend on other settings. */
function applyFieldDependencies() {
  const resumeSlaves = Number(PhaseUI.config.first_step || 1) > 1;
  if (resumeSlaves) {
    PhaseUI.config.process_master = false;
    const processMaster = byId("field-process_master");
    if (processMaster) {
      processMaster.checked = false;
      const switchWrap = processMaster.closest(".switch-wrap");
      if (switchWrap) updateSwitchState(switchWrap,false);
    }
  }
  setFieldDisabled("master_date", Boolean(PhaseUI.config.auto_master));
  if (PhaseUI.active === "master") CskMasterPanel.render();
  const availableDates = byId("available-master-dates");
  if (availableDates) availableDates.disabled = Boolean(PhaseUI.config.auto_master);
  setFieldDisabled("process_master", resumeSlaves);
  setFieldDisabled("dem_file", PhaseUI.config.dem_name !== "External DEM");
  setFieldDisabled("dem_file_coreg", PhaseUI.config.dem_name_coreg !== "External DEM");
  setFieldDisabled("epsg_code", Boolean(PhaseUI.config.auto_epsg), true);
  updateResumeWarning();
}

/** Warn on the master/slaves pages when processing resumes after step 1. */
function updateResumeWarning() {
  const warning = byId("resume-warning");
  if (!warning) return;
  const resumeSlaves = Number(PhaseUI.config.first_step || 1) > 1;
  const relevantPage = ["master","slaves"].includes(PhaseUI.active);
  warning.classList.toggle("hidden", !resumeSlaves || !relevantPage);
  if (resumeSlaves) {
    byId("resume-warning-step").textContent = textValue(PhaseUI.config.first_step);
  }
}

/** Disable a field; AUTOMATIC marks its value as detected. */
function setFieldDisabled(id, disabled, automatic = false) {
  const control = byId(`field-${id}`);
  if (!control) return;
  control.disabled = disabled;
  const wrapper = control.closest(".field");
  wrapper?.classList.toggle("inactive", disabled);
  wrapper?.classList.toggle("detected", disabled && automatic);
  const browse = wrapper?.querySelector(".browse-button");
  if (browse) browse.disabled = disabled;
}

/** With automatic EPSG, derive the code from the AOI. */
function applyAutomaticEpsg() {
  if (!Boolean(PhaseUI.config.auto_epsg)) return;
  const code = estimateEpsg(
    Number(PhaseUI.config.lon_min), Number(PhaseUI.config.lat_min),
    Number(PhaseUI.config.lon_max), Number(PhaseUI.config.lat_max)
  );
  if (!code) return;
  PhaseUI.config.epsg_code = String(code);
  const control = byId("field-epsg_code");
  if (control) control.value = String(code);
}

/** UTM (or polar stereographic) EPSG code for the AOI centre; 0 if invalid. */
function estimateEpsg(lonMin, latMin, lonMax, latMax) {
  if (![lonMin, latMin, lonMax, latMax].every(Number.isFinite)
      || lonMin >= lonMax || latMin >= latMax) return 0;
  const lon = (lonMin + lonMax) / 2;
  const lat = (latMin + latMax) / 2;
  if (lat >= 84) return 3413;
  if (lat <= -80) return 3031;
  let zone = Math.min(60, Math.max(1, Math.floor((lon + 180) / 6) + 1));
  if (lat >= 56 && lat < 64 && lon >= 3 && lon < 12) zone = 32;
  else if (lat >= 72 && lat < 84) {
    if (lon >= 0 && lon < 9) zone = 31;
    else if (lon < 21) zone = 33;
    else if (lon < 33) zone = 35;
    else if (lon < 42) zone = 37;
  }
  return (lat >= 0 ? 32600 : 32700) + zone;
}

/** Status indicator, buttons and processing-range bar. */
function renderStatus() {
  byId("move-next").classList.toggle("hidden", !(PhaseUI.state?.embedded && PhaseUI.state?.status === "success"));
  const status = PhaseUI.state?.status || "idle";
  const detail = PhaseUI.state?.statusDetail || "Ready";
  const dirty = PhaseUI.localDirty;
  byId("status-dot").className = `status-dot ${status}`;
  byId("status-title").textContent = dirty && status !== "running" ? "Unsaved" : status;
  byId("status-detail").textContent = dirty && status !== "running" ? "Changes will be saved on Start" : detail;
  byId("dirty-banner").classList.toggle("hidden", !dirty || PhaseUI.state?.running);
  byId("start-button").disabled = Boolean(PhaseUI.state?.running);
  byId("save-button").disabled = PhaseUI.state?.running;
  byId("load-button").disabled = PhaseUI.state?.running;
  byId("stop-button").disabled = !PhaseUI.state?.running;
  const first = Number(PhaseUI.config.first_step || 1);
  const width = Math.max(0, Math.min(100, ((7 - first) / 6) * 100));
  byId("range-progress").style.marginLeft = `${100 - width}%`;
  byId("range-progress").style.width = `${width}%`;
  byId("range-label").textContent = `${PhaseUI.config.constellation || "Satellite"} · ${stepRangeLabel(first)}`;
}

/** Description of the steps run when starting at step FIRST. */
function stepRangeLabel(first) {
  const descriptions = {
    1: "Prepare slaves", 2: "Split / subset", 3: "Coregister + IFG",
    4: "StaMPS export", 5: "Average intensity", 6: "Terrain correction",
  };
  return `${first} ${descriptions[first] || "Resume"} → 6 Terrain correction`;
}

/** Settings summary on the run monitor. */
function renderSummary() {
  byId("summary-constellation").textContent = PhaseUI.config.constellation || "—";
  byId("summary-first").textContent = PhaseUI.config.first_step ? stepRangeLabel(Number(PhaseUI.config.first_step)) : "—";
  byId("summary-master").textContent = PhaseUI.config.auto_master ? "Automatic" : (PhaseUI.config.master_date || "Manual");
  byId("summary-epsg").textContent = PhaseUI.config.epsg_code ? `EPSG:${PhaseUI.config.epsg_code}` : "—";
}

/** Apply a progress update from MATLAB. */
function receiveRunProgress(progress) {
  if (!progress) return;
  PhaseUI.runProgress = { ...PhaseUI.runProgress, ...progress };
  renderRunProgress();
  if (PhaseUI.state?.running && byId("status-detail")) {
    byId("status-detail").textContent = PhaseUI.runProgress.phase || "Processing";
  }
}

/** Advance the elapsed time by one second while running (MATLAB sends the remaining time). */
function tickRunClock() {
  if (!PhaseUI.state?.running) return;
  PhaseUI.runProgress.elapsedSeconds = Number(PhaseUI.runProgress.elapsedSeconds || 0) + 1;
  renderRunProgress();
}

/** The shared run monitor of the run page (created on first use). */
function runMonitor() {
  if (!PhaseUI.monitor) PhaseUI.monitor = PhaseRunMonitor.attach(byId("run-page"));
  return PhaseUI.monitor;
}

/** Status card and stage list of the run monitor. */
function renderRunProgress() {
  const monitor = runMonitor();
  if (!monitor) return;
  const progress = PhaseUI.runProgress || {};
  const state = PhaseUI.state || {};
  const status = state.running ? "running" : (state.status || "idle");
  const stages = preprocessingStages(status);
  const current = stages.find(stage => stage.state === "active");
  const eta = Number(progress.etaSeconds);
  monitor.setStatus({
    status,
    title: status === "running" && current ? current.label : undefined,
    phase: status === "running" ? (current ? current.detail || "" : progress.phase)
      : (["error", "stopped"].includes(status) && progress.phase ? `Stopped during ${progress.phase}` : ""),
    percentage: status === "success" ? 100 : progress.percentage,
    indeterminate: progress.indeterminate,
    elapsedSeconds: progress.elapsedSeconds,
    etaSeconds: Number.isFinite(eta) && eta >= 0 ? eta : (status === "running" ? -1 : undefined),
    etaHighSeconds: progress.etaHighSeconds,
    startedAt: progress.startedAt || null,
  });
  monitor.setStages(stages);
}

/** Preprocessing steps 1-6 for this constellation, with the step reached so far. */
function preprocessingStages(status) {
  const labels = ["Prepare acquisitions",
    constellationCode() === "CSK" ? "Subset slave images" : "Split slave images",
    "Coregistration and interferograms", "Export StaMPS inputs", "Average intensity", "Terrain correction"];
  const first = Number(PhaseUI.config.first_step || 1);
  const phase = String(PhaseUI.runProgress?.phase || "");
  const matched = labels.findIndex(label => phase.startsWith(label)) + 1;
  if (status === "running" && matched) PhaseUI.runReached = Math.max(PhaseUI.runReached, matched);
  const reached = PhaseUI.runReached;
  const finishing = status === "running" && !matched && Number(PhaseUI.runProgress?.percentage) >= 92;
  return labels.map((label, index) => {
    const step = index + 1;
    if (step < first) return { label, state: "skipped" };
    let stageState = "pending";
    if (status === "success" || finishing || (reached && step < reached)) stageState = "done";
    else if (reached === step) stageState = status === "running" ? "active" : (["error", "stopped"].includes(status) ? "failed" : "pending");
    const item = { label: `${step} · ${label}`, state: stageState };
    if (stageState === "active" && phase.length > label.length) item.detail = phase.slice(label.length).replace(/^\s*·\s*/, "");
    return item;
  });
}

/** Images page: imported files and, for Sentinel-1, the downloader. */
function renderImagesPanel() {
  const isSEN = constellationCode() === "SEN";
  byId("sentinel-tools").classList.toggle("hidden", !isSEN);
  if (!isSEN) {
    PhaseUI.downloaderOpen = false;
  }
  byId("import-description").textContent = isSEN
    ? "Move or copy Sentinel-1 ZIP products into the project slaves folder."
    : "Copy COSMO-SkyMed HDF5 products into the project slaves folder.";
  byId("downloader-panel").classList.toggle("hidden", !isSEN || !PhaseUI.downloaderOpen);
  renderSlaveInventory();
  if (isSEN) {
    renderDownloader();
    renderTransfer();
  }
}

/** AOI map with the footprints of the imported images. */
function renderMap() {
  if (!PhaseUI.aoiMap || !PhaseUI.state?.map) return;
  const mapData = PhaseUI.state.map;
  const footprintLabel = constellationCode() === "SEN" ? "Local Sentinel-1" : "Local COSMO-SkyMed";
  const footprints = asArray(mapData.footprints).filter(item => String(item?.source || "") === footprintLabel);
  PhaseUI.aoiMap.setData({
    coastlines: asArray(mapData.coastlines),
    footprints,
    polygon: matrix(mapData.polygon),
  });
  const polygon = matrix(mapData.polygon);
  updateMapMeta(polygon, footprints.length);
}

/** Store the AOI drawn on the map as bounding box and send it to MATLAB. */
function handleMapPolygon(polygon) {
  if (!polygon || polygon.length < 3) return;
  const closed = closePolygon(polygon);
  const lons = closed.map(point => Number(point[0]));
  const lats = closed.map(point => Number(point[1]));
  const bbox = {
    minLon: Math.min(...lons), maxLon: Math.max(...lons),
    minLat: Math.min(...lats), maxLat: Math.max(...lats),
  };
  PhaseUI.config.lon_min = formatCoordinate(bbox.minLon);
  PhaseUI.config.lon_max = formatCoordinate(bbox.maxLon);
  PhaseUI.config.lat_min = formatCoordinate(bbox.minLat);
  PhaseUI.config.lat_max = formatCoordinate(bbox.maxLat);
  applyAutomaticEpsg();
  PhaseUI.localDirty = true;
  updateMapMeta(closed, PhaseUI.aoiMap.footprints.length);
  renderStatus(); renderSummary(); renderNavigation();
  send("MapAoiChanged", { polygon: closed, bbox });
}

/** Redraw the AOI from the bounding box in the settings. */
function resetMapAoi() {
  const polygon = bboxPolygonFromConfig();
  PhaseUI.aoiMap.setPolygon(polygon, true);
  handleMapPolygon(polygon);
}

/** Bounding box and footprint count under the AOI map. */
function updateMapMeta(polygon, footprintCount) {
  if (polygon && polygon.length) {
    const lons = polygon.map(point => Number(point[0]));
    const lats = polygon.map(point => Number(point[1]));
    byId("map-bbox").textContent = `${formatCoordinate(Math.min(...lons))}, ${formatCoordinate(Math.min(...lats))} → ${formatCoordinate(Math.max(...lons))}, ${formatCoordinate(Math.max(...lats))}`;
  } else {
    byId("map-bbox").textContent = "No AOI drawn";
  }
  byId("map-footprint-count").textContent = footprintCount
    ? `${footprintCount} footprint${footprintCount === 1 ? "" : "s"} from slaves`
    : "No footprint in slaves";
}

/** Open or close the ASF downloader. */
function toggleDownloader(open) {
  PhaseUI.downloaderOpen = open;
  renderImagesPanel();
  if (open) window.setTimeout(() => {
    byId("downloader-panel").scrollIntoView({ behavior: "smooth", block: "start" });
    PhaseUI.downloadMap?.queueRender();
  }, 30);
}

/** Table of the images in the slaves folder. */
function renderSlaveInventory() {
  const isSEN = constellationCode() === "SEN";
  const files = asArray(PhaseUI.state?.slaves).filter(file => isSEN
    ? String(file?.type || "") === "Sentinel-1"
    : ["CSK", "CSG"].includes(String(file?.type || "")));
  byId("slaves-count").textContent = `${files.length} file${files.length === 1 ? "" : "s"}`;
  const body = byId("slaves-table-body");
  if (!files.length) {
    body.innerHTML = `<tr><td colspan="5" class="empty-cell">No ${isSEN ? "Sentinel-1 ZIP" : "COSMO-SkyMed HDF5"} files in slaves</td></tr>`;
    return;
  }
  body.innerHTML = files.map(file => `<tr>
    <td class="file-cell" title="${escapeAttribute(file.relativePath || file.name)}">${escapeHtml(file.name)}</td>
    <td>${escapeHtml(file.date || "—")}</td><td>${escapeHtml(file.type || "—")}</td>
    <td class="${/ready|processed/i.test(file.status || "") ? "status-ready" : ""}">${escapeHtml(file.status || "—")}</td>
    <td>${formatBytes(file.sizeBytes)}</td></tr>`).join("");
}

/** ASF downloader: login, filters, results and map. */
function renderDownloader() {
  const downloader = PhaseUI.state?.downloader || {};
  const results = asArray(downloader.results);
  const signature = results.map(item => item.sceneName).join("|");
  const resultsChanged = signature !== PhaseUI.asfResultSignature;
  if (resultsChanged) {
    PhaseUI.asfResultSignature = signature;
    PhaseUI.selectedAsfNames = new Set(results.filter(item => item.selected).map(item => String(item.sceneName)));
  }
  if (!PhaseUI.asfFiltersLoaded) {
    populateAsfFilters(downloader.filters || defaultAsfFilters());
    PhaseUI.asfFiltersLoaded = true;
  }

  const loggedIn = Boolean(downloader.loggedIn);
  byId("earthdata-signed-out").classList.toggle("hidden", loggedIn);
  byId("earthdata-signed-in").classList.toggle("hidden", !loggedIn);
  byId("earthdata-user").textContent = loggedIn ? `Signed in as ${downloader.username || "Earthdata user"}` : "Signed in";
  if (!loggedIn && downloader.username && !byId("earthdata-username").value) {
    byId("earthdata-username").value = downloader.username;
  }

  const sortedResults = sortAsfResults(results);
  renderAsfResults(sortedResults, Boolean(downloader.busy));
  renderDownloadMap(results, resultsChanged);
  byId("asf-recommended").textContent = downloader.recommended || "Run a search to load compatible acquisitions.";
  byId("asf-result-summary").textContent = `${results.length} product${results.length === 1 ? "" : "s"} · ${formatGigabytes(downloader.totalSizeGB)}`;
  byId("downloader-status").textContent = downloader.status || "Downloader ready";
  byId("asf-sort-key").value = PhaseUI.asfSortKey;
  byId("asf-sort-direction").textContent = sortDirectionLabel(
    PhaseUI.asfSortKey, PhaseUI.asfSortDirection
  );
  byId("search-asf").disabled = Boolean(downloader.busy);
  byId("earthdata-login").disabled = Boolean(downloader.busy);
}

/** ASF results sorted by the selected key and direction. */
function sortAsfResults(results) {
  const direction = PhaseUI.asfSortDirection === "desc" ? -1 : 1;
  const key = PhaseUI.asfSortKey;
  return [...results].sort((left, right) => {
    let comparison;
    if (key === "path") comparison = Number(left.pathNumber || 0) - Number(right.pathNumber || 0);
    else if (key === "frame") comparison = Number(left.frameNumber || 0) - Number(right.frameNumber || 0);
    else comparison = String(left.date || "").localeCompare(String(right.date || ""));
    if (!comparison) comparison = String(left.sceneName || "").localeCompare(String(right.sceneName || ""));
    return comparison * direction;
  });
}

/** Label of the sort-direction button. */
function sortDirectionLabel(key, direction) {
  if (key === "date") return direction === "asc" ? "Oldest first" : "Newest first";
  return direction === "asc" ? "Lowest first" : "Highest first";
}

/** Footprints of the ASF results and the download AOI. */
function renderDownloadMap(results, fitResults) {
  if (!PhaseUI.downloadMap) return;
  const selected = PhaseUI.selectedAsfNames;
  const footprints = results.map((item, index) => ({
    id: item.id || `asf-${index + 1}`,
    name: item.sceneName || `ASF product ${index + 1}`,
    source: "ASF search",
    selected: selected.has(String(item.sceneName)),
    coordinates: matrix(item.coordinates),
  }));
  const polygon = matrix(PhaseUI.state?.downloader?.polygon);
  PhaseUI.downloadMap.setData({
    coastlines: asArray(PhaseUI.state?.map?.coastlines),
    footprints,
    polygon,
  });
  updateDownloadAoiSummary(polygon);
  if (fitResults && footprints.length && PhaseUI.downloaderOpen) {
    window.setTimeout(() => PhaseUI.downloadMap.fitToFootprints(false), 20);
  }
}

/** Table of ASF results with selection checkboxes. */
function renderAsfResults(results, busy) {
  const body = byId("asf-results-body");
  if (!results.length) {
    body.innerHTML = `<tr><td colspan="8" class="empty-cell">No ASF results</td></tr>`;
  } else {
    body.innerHTML = results.map(item => {
      const name = String(item.sceneName || "");
      return `<tr><td><input class="asf-result-check" type="checkbox" data-scene="${escapeAttribute(name)}" ${PhaseUI.selectedAsfNames.has(name) ? "checked" : ""}></td>
        <td>${escapeHtml(item.date || "—")}</td><td>${escapeHtml(item.time || "—")}</td>
        <td>${escapeHtml(item.pathNumber)}</td><td>${escapeHtml(item.frameNumber)}</td>
        <td>${escapeHtml(item.direction || "—")}</td><td>${formatGigabytes(item.sizeGB)}</td>
        <td class="file-cell" title="${escapeAttribute(name)}">${escapeHtml(name)}</td></tr>`;
    }).join("");
    body.querySelectorAll(".asf-result-check").forEach(control => control.addEventListener("change", () => {
      if (control.checked) PhaseUI.selectedAsfNames.add(control.dataset.scene);
      else PhaseUI.selectedAsfNames.delete(control.dataset.scene);
      updateAsfSelectionControls(results, busy);
      renderDownloadMap(results, false);
    }));
  }
  updateAsfSelectionControls(results, busy);
}

/** "Select all" and "Download selected" state for the ASF results. */
function updateAsfSelectionControls(results, busy) {
  const selectedCount = results.filter(item => PhaseUI.selectedAsfNames.has(String(item.sceneName))).length;
  const selectAll = byId("asf-select-all");
  selectAll.checked = Boolean(results.length) && selectedCount === results.length;
  selectAll.indeterminate = selectedCount > 0 && selectedCount < results.length;
  selectAll.disabled = busy || !results.length;
  const button = byId("download-selected");
  button.disabled = busy || selectedCount === 0;
  button.textContent = selectedCount ? `Download selected (${selectedCount})` : "Download selected";
}

/** Select or clear every ASF result. */
function selectAllAsf(checked) {
  const results = asArray(PhaseUI.state?.downloader?.results);
  PhaseUI.selectedAsfNames = new Set(checked ? results.map(item => String(item.sceneName)) : []);
  renderAsfResults(results, Boolean(PhaseUI.state?.downloader?.busy));
  renderDownloadMap(results, false);
}

/** Store the download AOI drawn on the map and send it to MATLAB. */
function handleDownloadPolygon(polygon) {
  if (!polygon || polygon.length < 3) return;
  const closed = closePolygon(polygon);
  if (PhaseUI.state?.downloader) PhaseUI.state.downloader.polygon = closed;
  updateDownloadAoiSummary(closed);
  send("DownloadAoiChanged", { polygon: closed });
}

/** Copy the processing AOI to the download map. */
function useProcessingAoiForDownload() {
  const polygon = matrix(PhaseUI.state?.map?.polygon);
  if (polygon.length < 4) {
    toast("Draw the processing AOI first, then reuse it here.");
    return;
  }
  PhaseUI.downloadMap.setPolygon(polygon, true);
  handleDownloadPolygon(polygon);
}

/** Bounding box of the download AOI. */
function updateDownloadAoiSummary(polygon) {
  const closed = matrix(polygon);
  if (closed.length < 3) {
    byId("download-aoi-summary").textContent = "No download AOI selected";
    return;
  }
  const lons = closed.map(point => point[0]);
  const lats = closed.map(point => point[1]);
  byId("download-aoi-summary").textContent = `AOI ${formatCoordinate(Math.min(...lons))}, ${formatCoordinate(Math.min(...lats))} → ${formatCoordinate(Math.max(...lons))}, ${formatCoordinate(Math.max(...lats))}`;
}

/** Default ASF filters: Sentinel-1 IW SLC. */
function defaultAsfFilters() {
  return {
    dataset: "SENTINEL-1", processingLevel: ["SLC"], beamMode: ["IW"],
    polarization: [], flightDirection: [], subtype: [], startDate: "", endDate: "",
    pathStart: "", pathEnd: "", frameStart: "", frameEnd: "", groupID: "",
    samplingRate: "", samplingUnit: "Month",
  };
}

/** Show FILTERS in the filter controls. */
function populateAsfFilters(filters) {
  const values = { ...defaultAsfFilters(), ...(filters || {}) };
  setValue("asf-start-date", dateInputValue(values.startDate));
  setValue("asf-end-date", dateInputValue(values.endDate));
  setValue("asf-path-start", values.pathStart);
  setValue("asf-path-end", values.pathEnd);
  setValue("asf-frame-start", values.frameStart);
  setValue("asf-frame-end", values.frameEnd);
  setValue("asf-group-id", values.groupID);
  setValue("asf-sampling-rate", values.samplingRate);
  setValue("asf-sampling-unit", values.samplingUnit || "Month");
  setCheckedValues("filter-processing-level", values.processingLevel);
  setCheckedValues("filter-beam-mode", values.beamMode);
  setCheckedValues("filter-polarization", values.polarization);
  setCheckedValues("filter-flight-direction", values.flightDirection);
  setCheckedValues("filter-subtype", values.subtype);
}

/** ASF filters from the filter controls. */
function collectAsfFilters() {
  return {
    dataset: "SENTINEL-1",
    processingLevel: checkedValues("filter-processing-level"),
    beamMode: checkedValues("filter-beam-mode"),
    polarization: checkedValues("filter-polarization"),
    flightDirection: checkedValues("filter-flight-direction"),
    subtype: checkedValues("filter-subtype"),
    startDate: byId("asf-start-date").value,
    endDate: byId("asf-end-date").value,
    pathStart: byId("asf-path-start").value,
    pathEnd: byId("asf-path-end").value,
    frameStart: byId("asf-frame-start").value,
    frameEnd: byId("asf-frame-end").value,
    groupID: byId("asf-group-id").value,
    samplingRate: byId("asf-sampling-rate").value,
    samplingUnit: byId("asf-sampling-unit").value,
  };
}

/** Restore the default ASF filters. */
function resetAsfFilters() {
  populateAsfFilters(defaultAsfFilters());
  toast("ASF filters reset to Sentinel-1 SLC / IW.");
}

/** Ask MATLAB to search ASF with the current filters. */
function searchAsf() {
  collectVisibleForm();
  send("DownloadSearch", { ...payload(), filters: collectAsfFilters() });
}

/** Send the Earthdata credentials to MATLAB; the password field is cleared. */
function loginEarthdata(prefix) {
  const username = byId(`${prefix}-username`).value.trim();
  const password = byId(`${prefix}-password`).value;
  if (!username || !password) {
    toast("Enter both Earthdata username and password.");
    return;
  }
  send("DownloadLogin", { username, password });
  byId(`${prefix}-password`).value = "";
}

/** Ask MATLAB to download the selected ASF products. */
function downloadSelectedAsf() {
  collectVisibleForm();
  send("DownloadSelected", { ...payload(), sceneNames: [...PhaseUI.selectedAsfNames] });
}

/** Update stack page: current stack, new images, settings and start. */
function renderUpdate() {
  const update = PhaseUI.state?.update || {};
  const stack = update.stack || {};
  const running = Boolean(PhaseUI.state?.running);
  const canUpdate = Boolean(stack.canUpdate);
  byId("update-steps").classList.toggle("hidden", !stack.exists);
  byId("refresh-update").disabled = Boolean(update.busy) || running;
  renderUpdateNotice(stack, running);
  if (!stack.exists) return;
  const dates = asArray(stack.dates);
  const newDates = asArray(stack.newDates);
  byId("update-stack-title").textContent = dates.length
    ? `${dates.length} images · ${longDate(stack.first)} – ${longDate(stack.last)}` : "Stack";
  const aoi = asArray(stack.aoi).map(formatCoordinate);
  byId("update-stack-facts").innerHTML = facts([
    ["Master image", longDate(stack.master)],
    ["Track", `${stack.track || "—"} ${String(stack.pass || "").toLowerCase()}`.trim()],
    ["Subswaths", asArray(stack.swaths).join(", ") || "—"],
    ["StaMPS dataset", stack.dataset || "Not created yet"],
    ["Area of interest", aoi.length === 4 ? `${aoi[0]}, ${aoi[1]} → ${aoi[2]}, ${aoi[3]}` : "—"],
  ]);
  renderUpdateImages(asArray(stack.images), newDates);
  renderUpdateSearch(update, running);
  renderUpdateSettings(stack, dates, newDates, running);
  renderUpdatePlan(stack, dates, newDates, running);
  ["update-import", "update-open-folder"].forEach(id => { byId(id).disabled = running || !canUpdate; });
}

/** Message above the steps: no stack, blocked, interrupted or unfinished run. */
function renderUpdateNotice(stack, running) {
  let title = "";
  let text = "";
  let action = "";
  if (stack.interrupted) {
    [title, text, action] = ["Interrupted update", stack.blocker, "Restore stack"];
  } else if (!stack.canUpdate) {
    title = stack.exists ? "This stack cannot be updated" : "No stack to update";
    text = stack.blocker || "Process the first images of this track, then come back here to add new ones.";
  } else if (Number(stack.finishStep) > 0) {
    title = "The last run is not complete";
    text = `${stack.finishReason} PHASE can finish it from step ${stack.finishStep} without processing the images again.`;
    action = "Finish the last run";
  }
  byId("update-notice").classList.toggle("hidden", !title || (running && Boolean(stack.exists)));
  byId("update-notice-title").textContent = title;
  byId("update-notice-text").textContent = text;
  const button = byId("update-notice-action");
  button.classList.toggle("hidden", !action);
  button.textContent = action;
}

/** Action of the notice: restore the stack or finish the last run. */
function runUpdateNotice() {
  if (PhaseUI.state?.update?.stack?.interrupted) { send("RestoreStack", {}); return; }
  startUpdate(true);
}

/** Images found in the project that are not in the stack yet. */
function renderUpdateImages(images, newDates) {
  byId("update-images-title").textContent = newDates.length
    ? `${newDates.length} new date${newDates.length === 1 ? "" : "s"} to add` : "No new images yet";
  byId("update-local").classList.toggle("hidden", !images.length);
  byId("update-local-body").innerHTML = images.map(image => {
    const use = image.status === "new";
    return `<tr class="${use ? "" : "not-used"}"><td>${image.date ? longDate(image.date) : "—"}</td>
      <td><span class="use-pill ${use ? "ok" : "off"}">${use ? "Will be added" : `Not used · ${escapeHtml(image.status)}`}</span></td>
      <td>${formatBytes(image.sizeBytes)}</td><td class="file-cell" title="${escapeAttribute(image.name)}">${escapeHtml(image.name)}</td></tr>`;
  }).join("");
}

/** ASF search for acquisitions newer than the stack. */
function renderUpdateSearch(update, running) {
  const context = update.context || {};
  const results = asArray(update.results);
  const signature = results.map(item => item.sceneName).join("|");
  if (signature !== PhaseUI.updateResultSignature) {
    PhaseUI.updateResultSignature = signature;
    PhaseUI.selectedUpdateNames = new Set(results.filter(item => item.selected !== false).map(item => String(item.sceneName)));
  }
  byId("update-context").textContent = context.available
    ? `Finds images of the same track and frame acquired after ${longDate(context.latestDate)}.`
    : (context.message || "No local Sentinel-1 stack context is available.");
  if (!byId("update-end-date").value) byId("update-end-date").value = todayInputValue();
  byId("search-update").disabled = Boolean(update.busy) || !context.available || running;
  byId("update-signed-out").classList.toggle("hidden", Boolean(PhaseUI.state?.downloader?.loggedIn));
  byId("update-status").textContent = update.busy || results.length || /failed|found|download/i.test(update.status || "")
    ? update.status || "" : "";
  byId("update-results").classList.toggle("hidden", !results.length);
  byId("update-sort-key").value = PhaseUI.updateSortKey;
  byId("update-sort-direction").textContent = sortDirectionLabel(
    PhaseUI.updateSortKey, PhaseUI.updateSortDirection
  );
  renderUpdateResults(sortUpdateResults(results), Boolean(update.busy) || running);
}

/** Settings fixed by the stack, free ones, and what is recomputed. */
function renderUpdateSettings(stack, dates, newDates, running) {
  const used = stack.settings || {};
  const labels = { polarisation: "Polarisation", dem_name: "Interferogram DEM", dem_file: "Interferogram DEM file",
    dem_name_coreg: "Coregistration DEM", dem_file_coreg: "Coregistration DEM file", dem_resampling: "DEM resampling" };
  const rows = Object.keys(labels)
    .filter(id => !id.startsWith("dem_file") || used[id.replace("file", "name")] === "External DEM")
    .map(id => [labels[id], used[id] || "—", String(used[id] ?? "") !== String(PhaseUI.config[id] ?? "")]);
  const products = [used.generate_lia ? "Local incidence angle" : "", used.generate_coherence ? "Coherence" : ""].filter(Boolean);
  const box = ["lon_min", "lat_min", "lon_max", "lat_max"];
  rows.push(["Optional rasters", products.join(", ") || "None", Boolean(used.generate_lia) !== Boolean(PhaseUI.config.generate_lia)
    || Boolean(used.generate_coherence) !== Boolean(PhaseUI.config.generate_coherence)]);
  rows.push(["Master image, track and AOI", "As in step 1",
    box.some(id => Math.abs(Number(used[id]) - Number(PhaseUI.config[id])) > 1e-6)]);
  byId("update-locked").innerHTML = facts(rows);

  const holder = byId("update-editable");
  const editable = ["cpu", "cache", "remove_slaves_after_processing", "remove_split_after_processing"];
  if (!holder.contains(document.activeElement)) {
    holder.innerHTML = "";
    editable.map(id => PhaseUI.schema.items.find(item => item.id === id)).filter(Boolean)
      .forEach(item => holder.appendChild(createField(item)));
  }
  holder.querySelectorAll("input").forEach(control => { control.disabled = running; });

  const total = dates.length + newDates.length;
  byId("update-recomputed").innerHTML = facts([
    ["Average intensity", `Mean of all the ${total} images`],
    ["StaMPS dataset", !stack.nextDataset ? "—" : stack.nextDatasetExists
      ? `${stack.nextDataset} (same months: the folder is reused)`
      : `${stack.nextDataset} (new folder${stack.dataset ? `; ${stack.dataset} is kept` : ""})`],
    ["PSI suitability map", "From the new average intensity"],
  ]);
}

/** What the update does, what to run afterwards, and the start button. */
function renderUpdatePlan(stack, dates, newDates, running) {
  const count = newDates.length;
  const last = [...dates, ...newDates].sort().pop();
  byId("update-plan-title").textContent = count
    ? `From ${dates.length} to ${dates.length + count} images, up to ${longDate(last)}` : "Update the stack";
  const list = count ? newDates.map(longDate).join(", ") : "the new dates";
  byId("update-plan").innerHTML = [
    `<strong>PHASE processes ${escapeHtml(list)}</strong>: split, coregistration, interferogram and StaMPS export.`,
    `<strong>Then run StaMPS PSI from its first step</strong> on ${escapeHtml(stack.nextDataset || "the updated dataset")}. The persistent scatterers are selected again on the longer series${stack.nextDatasetExists ? "; the previous StaMPS results in this folder are replaced" : ""}.`,
    "<strong>Finally repeat Displacement Modeling</strong> with the new export. Earlier models are not changed.",
  ].map(text => `<li>${text}</li>`).join("");
  const estimate = asArray(stack.estimate).map(Number);
  const button = byId("start-update");
  button.disabled = running || !stack.canUpdate || !count;
  byId("start-update-hint").textContent = running ? "Processing is running."
    : !stack.canUpdate ? "See the message at the top."
      : !count ? "Import or download new images first."
        : estimate.length === 2 ? `Estimated time: ${PhaseRunMonitor.remaining(estimate[0], estimate[1])}, from earlier runs.`
          : "The time is estimated once the first images are processed.";
}

/** Start the update, or finish the last run on the whole stack. */
function startUpdate(finish = false) {
  collectVisibleForm();
  send("StartUpdate", { ...payload(), finish });
  PhaseUI.active = "run";
  renderNavigation();
  renderPage();
}

/** Definition-list rows [label, value, differs]; DIFFERS marks another value in the form. */
function facts(rows) {
  return rows.map(([label, value, differs]) => `<div><dt>${escapeHtml(label)}</dt><dd>${escapeHtml(value)}${
    differs ? '<span class="use-pill off" title="The Preprocessing pages show another value: the update uses the one of the stack.">form value ignored</span>' : ""}</dd></div>`).join("");
}

/** YYYYMMDD as "4 Oct 2026". */
function longDate(value) {
  const iso = toIsoDate(value);
  if (!iso) return "—";
  return new Date(`${iso}T00:00:00Z`).toLocaleDateString("en-GB", { day: "numeric", month: "short", year: "numeric", timeZone: "UTC" });
}

/** Stack-update results sorted by the selected key and direction. */
function sortUpdateResults(results) {
  const direction = PhaseUI.updateSortDirection === "desc" ? -1 : 1;
  const key = PhaseUI.updateSortKey;
  return [...results].sort((left, right) => {
    let comparison;
    if (key === "path") comparison = Number(left.pathNumber || 0) - Number(right.pathNumber || 0);
    else if (key === "frame") comparison = Number(left.frameNumber || 0) - Number(right.frameNumber || 0);
    else comparison = String(left.date || left.startTime || "")
      .localeCompare(String(right.date || right.startTime || ""));
    return (comparison || String(left.sceneName || "").localeCompare(String(right.sceneName || ""))) * direction;
  });
}

/** Table of stack-update results with selection checkboxes. */
function renderUpdateResults(results, busy) {
  const body = byId("update-results-body");
  if (!results.length) {
    body.innerHTML = `<tr><td colspan="7" class="empty-cell">No update search results</td></tr>`;
  } else {
    body.innerHTML = results.map(item => {
      const name = String(item.sceneName || "");
      return `<tr><td><input class="update-result-check" type="checkbox" data-scene="${escapeAttribute(name)}" ${PhaseUI.selectedUpdateNames.has(name) ? "checked" : ""}></td>
        <td>${escapeHtml(item.date ? longDate(item.date) : item.startTime || "—")}</td>
        <td>${escapeHtml(item.pathNumber || "—")}</td><td>${escapeHtml(item.frameNumber || "—")}</td>
        <td>${escapeHtml(item.platform || "Sentinel-1")}</td>
        <td>${escapeHtml(item.polarization || "—")}</td><td class="file-cell" title="${escapeAttribute(name)}">${escapeHtml(name)}</td></tr>`;
    }).join("");
    body.querySelectorAll(".update-result-check").forEach(control => control.addEventListener("change", () => {
      if (control.checked) PhaseUI.selectedUpdateNames.add(control.dataset.scene);
      else PhaseUI.selectedUpdateNames.delete(control.dataset.scene);
      updateUpdateSelectionControls(results, busy);
    }));
  }
  updateUpdateSelectionControls(results, busy);
}

/** "Select all" and "Download selected" state for the update results. */
function updateUpdateSelectionControls(results, busy) {
  const selectedCount = results.filter(item => PhaseUI.selectedUpdateNames.has(String(item.sceneName))).length;
  const selectAll = byId("update-select-all");
  selectAll.checked = Boolean(results.length) && selectedCount === results.length;
  selectAll.indeterminate = selectedCount > 0 && selectedCount < results.length;
  selectAll.disabled = busy || !results.length;
  const button = byId("download-update");
  button.disabled = busy || selectedCount === 0;
  button.textContent = selectedCount ? `Download selected (${selectedCount})` : "Download selected";
}

/** Select or clear every update result. */
function selectAllUpdate(checked) {
  const results = asArray(PhaseUI.state?.update?.results);
  PhaseUI.selectedUpdateNames = new Set(checked ? results.map(item => String(item.sceneName)) : []);
  renderUpdateResults(results, Boolean(PhaseUI.state?.update?.busy));
}

/** Ask MATLAB for images newer than the stack, up to the end date. */
function searchUpdate() {
  send("SearchUpdate", { endDate: compactDate(byId("update-end-date").value) });
}

/** Ask MATLAB to download the selected update images. */
function downloadSelectedUpdate() {
  send("DownloadUpdate", { sceneNames: [...PhaseUI.selectedUpdateNames] });
}

/** Show the running transfer on the downloader or update card. */
function renderTransfer() {
  const transfer = PhaseUI.state?.transfer || {};
  renderTransferCard("download", transfer, transfer.kind === "initial");
  renderTransferCard("update", transfer, transfer.kind === "update");
}

/** Progress, file, stop and retry controls of one transfer card. */
function renderTransferCard(prefix, transfer, matches) {
  const card = byId(`${prefix}-transfer-card`);
  if (!card) return;
  card.classList.toggle("hidden", !matches);
  if (!matches) return;
  const percentage = Math.max(0, Math.min(100, Number(transfer.percentage) || 0));
  const currentIndex = Number(transfer.currentIndex) || 0;
  const totalFiles = Number(transfer.totalFiles) || 0;
  const currentBytes = Number(transfer.currentBytes) || 0;
  const currentTotal = Number(transfer.currentTotalBytes) || 0;
  byId(`${prefix}-transfer-percent`).textContent = `${percentage < 100 ? percentage.toFixed(1) : 100}%`;
  byId(`${prefix}-transfer-progress`).style.strokeDashoffset = String(163.36 * (1 - percentage / 100));
  byId(`${prefix}-transfer-count`).textContent = `Image ${currentIndex} of ${totalFiles}`;
  byId(`${prefix}-transfer-bytes`).textContent = currentTotal
    ? `${formatBytes(currentBytes)} of ${formatBytes(currentTotal)}`
    : `${formatBytes(currentBytes)} downloaded`;
  byId(`${prefix}-transfer-file`).textContent = transfer.currentFile || transfer.message || "Waiting to start";
  const messageNode = prefix === "download" ? byId("downloader-status") : byId("update-transfer-message");
  messageNode.textContent = transfer.message || "Download ready";
  const stopButton = byId(`stop-${prefix}-transfer`);
  stopButton.disabled = !transfer.canStop;
  stopButton.classList.toggle("hidden", !transfer.canStop);
  const retryButton = byId(`retry-${prefix}-transfer`);
  const canRetry = !transfer.active && ["failed", "stopped"].includes(transfer.phase);
  retryButton.classList.toggle("hidden", !canRetry);
  retryButton.disabled = !canRetry;
  const state = { completed: "success", failed: "error", stopped: "stopped" }[transfer.phase] || (transfer.active ? "running" : "idle");
  card.dataset.state = state;
  card.querySelector("[data-transfer-badge]").textContent =
    { success: "Completed", error: "Failed", stopped: "Stopped", running: "Downloading", idle: "Ready" }[state];
}

/** Add one log line to the console. */
function appendLog(entry) {
  if (!entry) return;
  PhaseUI.logs.push(entry);
  runMonitor()?.append(entry);
}

/** Rebuild the console from PhaseUI.logs. */
function renderLogs() {
  runMonitor()?.setEntries(PhaseUI.logs);
}

/** Send the settings to MATLAB for saving. */
function save() { collectVisibleForm(); send("Save", payload()); }
/** Send the settings and start processing; show the run monitor. */
function start() { collectVisibleForm(); PhaseUI.active = "run"; renderNavigation(); renderPage(); send("Start", payload()); }
/** SAR tracks of the project: one area, one image stack per orbit or sensor. */
function renderTracks() {
  const tracks = PhaseUI.state?.tracks || {};
  byId("track-control").classList.toggle("hidden", !tracks.available);
  const list = asArray(tracks.list);
  const busy = Boolean(PhaseUI.state?.running) || Boolean(PhaseUI.state?.transfer?.active) || Boolean(PhaseUI.state?.update?.busy);
  // A selector only when there is something to choose; otherwise the name.
  const select = byId("track-select");
  const several = list.length > 1;
  select.classList.toggle("hidden", !several);
  select.innerHTML = list.map(track => `<option value="${escapeHtml(track.id)}">${escapeHtml(track.name)}</option>`).join("");
  select.value = tracks.active || "";
  select.disabled = busy;
  const active = list.find(track => track.id === tracks.active);
  const single = byId("track-single");
  single.classList.toggle("hidden", several);
  single.textContent = active?.name || "One track";
  byId("track-add").disabled = busy;
  byId("track-rename").classList.toggle("hidden", !list.length);
  byId("track-rename").disabled = busy;
  // A new track starts empty: say what to do next until it has images.
  const empty = several && asArray(PhaseUI.state?.slaves).length === 0 && !PhaseUI.state?.running;
  byId("track-banner").classList.toggle("hidden", !empty);
  byId("track-banner-title").textContent = `Track ${active?.name || ""}`.trim();
}

/** Open the track dialog to add a track or rename the active one. */
function openTrackDialog(mode) {
  const tracks = PhaseUI.state?.tracks || {};
  const list = asArray(tracks.list);
  const dialog = byId("track-dialog");
  dialog.dataset.mode = mode;
  const adding = mode === "add";
  byId("track-dialog-title").textContent = adding ? "Add another track" : "Rename the track";
  byId("track-dialog-text").classList.toggle("hidden", !adding);
  byId("track-current-row").classList.toggle("hidden", !adding || list.length > 0);
  byId("track-name-label").textContent = adding ? "New track" : "Track name";
  const active = list.find(track => track.id === tracks.active);
  byId("track-name").value = adding ? "" : (active?.name || "");
  byId("track-confirm").textContent = adding ? "Add and switch" : "Rename";
  dialog.showModal();
  byId("track-name").focus();
}

/** Track selector, dialog and their events. */
function bindTracks() {
  listen("track-select", "change", event => {
    collectVisibleForm();
    send("SelectTrack", { ...payload(), id: event.target.value, dirty: Boolean(PhaseUI.localDirty) });
  });
  listen("track-add", "click", () => openTrackDialog("add"));
  listen("track-rename", "click", () => openTrackDialog("rename"));
  listen("track-cancel", "click", () => byId("track-dialog").close());
  listen("track-form", "submit", event => {
    event.preventDefault();
    const name = byId("track-name").value.trim();
    if (!name) { byId("track-name").focus(); return; }
    const dialog = byId("track-dialog");
    if (dialog.dataset.mode === "add") {
      collectVisibleForm();
      send("AddTrack", { ...payload(), name, currentName: byId("track-current-name").value.trim(),
        dirty: Boolean(PhaseUI.localDirty) });
    } else {
      send("RenameTrack", { id: PhaseUI.state?.tracks?.active || "", name });
    }
    dialog.close();
  });
}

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
/** "CSK" for COSMO-SkyMed settings, otherwise "SEN". */
function constellationCode() { return /^COSMO/i.test(PhaseUI.config.constellation || "") ? "CSK" : "SEN"; }
/** Closed polygon of the AOI bounding box in the settings. */
function bboxPolygonFromConfig() {
  const minLon = Number(PhaseUI.config.lon_min), maxLon = Number(PhaseUI.config.lon_max);
  const minLat = Number(PhaseUI.config.lat_min), maxLat = Number(PhaseUI.config.lat_max);
  return [[minLon,minLat],[maxLon,minLat],[maxLon,maxLat],[minLon,maxLat],[minLon,minLat]];
}
/** N x 2 numeric [lon, lat] rows from MATLAB JSON. */
function matrix(value) {
  if (!value) return [];
  if (Array.isArray(value) && value.length && Array.isArray(value[0])) return value.map(row => [Number(row[0]), Number(row[1])]);
  return [];
}
/**
 * POINTS as numbers, closed on the first vertex.
 * Note: this global replaces the homonymous helper of map.js, loaded earlier.
 */
function closePolygon(points) {
  const result = points.map(point => [Number(point[0]), Number(point[1])]);
  if (!result.length) return result;
  const first = result[0], last = result[result.length - 1];
  if (first[0] !== last[0] || first[1] !== last[1]) result.push([...first]);
  return result;
}
/** Coordinate with up to six decimals, without trailing zeros. */
function formatCoordinate(value) { return Number(value).toFixed(6).replace(/0+$/, "").replace(/\.$/, ""); }
/** Settings group with identifier ID. */
function findGroup(id) { return PhaseUI.schema.groups.find(group => group.id === id); }
/** document.getElementById shorthand. */
function byId(id) { return document.getElementById(id); }
/** Add an event listener to element ID, if it exists. */
function listen(id, eventName, callback) {
  const node = byId(id);
  if (node) node.addEventListener(eventName, callback);
}
/** VALUE as an array (MATLAB sends single structs unwrapped). */
function asArray(value) { if (!value) return []; return Array.isArray(value) ? value : [value]; }
/** VALUE as text; null and undefined become "". */
function textValue(value) { return value === null || value === undefined ? "" : String(value); }
/**
 * VALUE as HTML-escaped text.
 * Note: this global replaces the homonymous helper of map.js, loaded earlier.
 */
function escapeHtml(value) { const node = document.createElement("div"); node.textContent = textValue(value); return node.innerHTML; }
/** VALUE escaped for an HTML attribute. */
function escapeAttribute(value) { return escapeHtml(value).replace(/`/g, "&#96;"); }
/** Values of the checked boxes inside CONTAINERID. */
function checkedValues(containerId) {
  return [...byId(containerId).querySelectorAll('input[type="checkbox"]:checked')].map(input => input.value);
}
/** Check exactly the boxes inside CONTAINERID whose value is in VALUES. */
function setCheckedValues(containerId, values) {
  const selected = new Set(asArray(values).map(String));
  byId(containerId).querySelectorAll('input[type="checkbox"]').forEach(input => { input.checked = selected.has(input.value); });
}
/** Set the value of input ID ("" for null). */
function setValue(id, value) { byId(id).value = value === null || value === undefined ? "" : String(value); }
/** Date without separators (YYYYMMDD). */
function compactDate(value) { return String(value || "").replace(/[^0-9]/g, ""); }
/** YYYYMMDD as the YYYY-MM-DD value of a date input. */
function dateInputValue(value) {
  const raw = compactDate(value);
  return raw.length === 8 ? `${raw.slice(0,4)}-${raw.slice(4,6)}-${raw.slice(6,8)}` : "";
}
/** Today's local date as YYYY-MM-DD. */
function todayInputValue() {
  const now = new Date();
  const local = new Date(now.getTime() - now.getTimezoneOffset() * 60000);
  return local.toISOString().slice(0, 10);
}
/** Byte count as B, KB, MB or GB. */
function formatBytes(value) {
  const bytes = Number(value) || 0;
  if (bytes >= 1024 ** 3) return `${(bytes / 1024 ** 3).toFixed(2)} GB`;
  if (bytes >= 1024 ** 2) return `${(bytes / 1024 ** 2).toFixed(1)} MB`;
  if (bytes >= 1024) return `${(bytes / 1024).toFixed(1)} KB`;
  return `${bytes} B`;
}
/** Size in GB with two decimals. */
function formatGigabytes(value) { return `${(Number(value) || 0).toFixed(2)} GB`; }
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

/** PSI suitability page: quality map, controls and build button. */
function renderQuality() {
  const data = PhaseUI.state?.quality;
  byId("build-quality").disabled = Boolean(PhaseUI.state?.running);
  byId("open-quality-folder").disabled = !data?.available;
  if (data?.available) {
    const [w,e,s,n] = data.grid.bounds;
    const signature = `${data.generatedAt}|${data.grid.bounds.join(",")}`;
    if (PhaseUI.qualitySignature !== signature) PhaseUI.qualityMap.initialised = false;
    PhaseUI.qualitySignature = signature;
    PhaseUI.qualityMap.setData({ coastlines: PhaseUI.state?.map?.coastlines || [],
      footprints: [{name:"Assessed preprocessing AOI", source:"PHASE", selected:true,
        coordinates:[[w,s],[e,s],[e,n],[w,n],[w,s]]}] });
  }
  PhaseUI.qualityControls.update(data);
  requestAnimationFrame(() => PhaseUI.qualityMap?.render());
}
