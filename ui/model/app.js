"use strict";

/** State of the Displacement Modeling interface (uihtml front end of phase_model.App). */
const ModelUI = {
  bridge: null,
  state: null,
  schema: { groups: [], fields: [] },
  config: {},
  active: "project",
  logs: [],
  localDirty: false,
  liveRaw: "",
  liveLines: [],
  liveTimer: null,
  clockTimer: null,
  clockReceivedAt: Date.now(),
  monitor: null,
  aoiMap: null,
  mapAoiSignature: "",
};

/** uihtml entry point: connect the MATLAB bridge and request the first state. */
function setup(htmlComponent) {
  ModelUI.bridge = htmlComponent;
  htmlComponent.addEventListener("SaveForRestart", event => {
    collectVisibleForm(false);
    send("SaveForRestart", { ...payload(), requestId: event.Data.requestId, dirty: Boolean(ModelUI.localDirty || ModelUI.state?.dirty) });
  });
  htmlComponent.addEventListener("CombineSettingsError", event => {
    ModelUI.combineSettingsError = event.Data;
    renderCombine();
  });
  htmlComponent.addEventListener("DataChanged", () => receiveState(htmlComponent.Data));
  htmlComponent.addEventListener("PhaseLog", event => appendLog(event.Data));
  htmlComponent.addEventListener("PhaseStatus", event => receiveStatus(event.Data));
  htmlComponent.addEventListener("MapTilesReady", event => handleMapTilesReady(event.Data));
  document.addEventListener("DOMContentLoaded", wireStaticControls, { once: true });
  if (document.readyState !== "loading") wireStaticControls();
  htmlComponent.sendEventToMATLAB("Ready", {});
  if (htmlComponent.Data) receiveState(htmlComponent.Data);
}

/** Attach handlers to the controls in index.html and create the AOI map (runs once). */
function wireStaticControls() {
  if (wireStaticControls.done) return;
  wireStaticControls.done = true;
  listen("root-button", "click", () => send("OpenRoot", {}));
  bindCombine();
  listen("load-button", "click", () => send("Load", {}));
  listen("save-button", "click", save);
  listen("banner-save", "click", save);
  listen("start-button", "click", start);
  listen("stop-button", "click", () => send("Stop", {}));
  listen("clear-log", "click", () => {
    ModelUI.logs = [];
    ModelUI.liveLines = [];
    renderLogs();
    send("ClearLog", {});
  });
  listen("previous-section", "click", () => moveSection(-1));
  listen("next-section", "click", () => {
    if (ModelUI.active === visibleGroups().at(-1)?.id) start();
    else moveSection(1);
  });
  ModelUI.aoiMap = new PhaseMap(byId("aoi-map"), {
    onPolygonChanged: handleMapPolygon,
    onTilesRequested: requests => {
      if (requests?.length) send("MapTilesRequested", { requests });
    },
    onDrawingChanged: drawing => {
      byId("map-draw").classList.toggle("hidden", drawing || !ModelUI.config.flag_AOIbb);
      byId("map-finish").classList.toggle("hidden", !drawing);
    },
  });
  listen("map-draw", "click", () => ModelUI.aoiMap.startDrawing());
  listen("map-finish", "click", () => ModelUI.aoiMap.finishDrawing());
  listen("map-fit", "click", () => {
    if (ModelUI.aoiMap.polygon.length) ModelUI.aoiMap.fitBounds(ModelUI.aoiMap.polygon);
    else ModelUI.aoiMap.fitToFootprints();
  });
  listen("map-rectangle", "click", useCoordinateRectangle);
  setupResults();
  if (!ModelUI.clockTimer) {
    ModelUI.clockTimer = window.setInterval(() => {
      if (ModelUI.state?.running) renderProgress();
    }, 1000);
  }
}

/** Adopt a new state from MATLAB and redraw everything. */
function receiveState(state) {
  if (!state || state.kind !== "state") return;
  const wasRunning = Boolean(ModelUI.state?.running);
  const diaryChanged = ModelUI.state?.liveLogUrl !== state.liveLogUrl;
  ModelUI.state = state;
  ModelUI.schema = state.schema || { groups: [], fields: [] };
  ModelUI.config = { ...(state.config || {}) };
  if (!ModelUI.config.customModelSource) ModelUI.config.customModelSource = ModelUI.config.customFunctionFile ? "function" : "expression";
  ModelUI.localDirty = Boolean(state.dirty);
  ModelUI.logs = asArray(state.logs);
  ModelUI.clockReceivedAt = Date.now();
  if (diaryChanged || (!wasRunning && state.running)) {
    ModelUI.liveRaw = "";
    ModelUI.liveLines = [];
  }
  if (!visibleGroups().some(group => group.id === ModelUI.active) && !["run", "combine"].includes(ModelUI.active)) {
    ModelUI.active = "project";
  }
  renderAll();
  syncLiveLogPolling();
}

/** Apply a status-only update (running, progress, dirty flag). */
function receiveStatus(status) {
  if (!status || !ModelUI.state) return;
  ModelUI.state = { ...ModelUI.state, ...status };
  ModelUI.localDirty = Boolean(status.dirty);
  ModelUI.clockReceivedAt = Date.now();
  renderStatus();
  renderProgress();
  syncLiveLogPolling();
}

/** Redraw every part of the interface from ModelUI. */
function renderAll() {
  renderNavigation();
  renderPage();
  renderStatus();
  renderProgress();
  renderLogs();
  renderResults();
  renderMap();
  byId("root-button").textContent = ModelUI.state?.rootDir || "PHASE project";
  byId("version").textContent = `PHASE Model ${ModelUI.state?.version || ""}`.trim();
}

/** Settings groups that apply to the selected processing type and dimension. */
function visibleGroups() {
  const dimension = ModelUI.config.projDim || "1D";
  const temporal = ["temporal", "temporal&NNI"].includes(ModelUI.config.procType);
  return asArray(ModelUI.schema.groups).filter(group => {
    const custom = ModelUI.config.deterministicModelMode === "custom";
    if (group.id === "custom") return !temporal && custom;
    if (group.id === "observations" || group.id === "splines") return temporal;
    if (group.id === "spatial1d") return !temporal && dimension === "1D";
    if (group.id === "spatial2d") return !temporal && dimension === "2D";
    return true;
  });
}

/** Sidebar: one entry per visible settings group, then the run monitor. */
function renderNavigation() {
  const nav = byId("navigation");
  nav.innerHTML = `<div class="nav-label">Configuration</div>`;
  visibleGroups().forEach((group, index) => {
    const button = document.createElement("button");
    button.type = "button";
    button.className = `nav-item${ModelUI.active === group.id ? " active" : ""}`;
    button.innerHTML = `<span class="nav-index">${index + 1}</span><span class="nav-title">${escapeHtml(group.title)}</span>`;
    button.addEventListener("click", () => switchPage(group.id));
    nav.appendChild(button);
  });
  nav.insertAdjacentHTML("beforeend", `<div class="nav-label">Tools</div>`);
  const monitor = document.createElement("button");
  monitor.type = "button";
  monitor.className = `nav-item${ModelUI.active === "run" ? " active" : ""}`;
  monitor.innerHTML = `<span class="nav-index">⌁</span><span class="nav-title">Run monitor</span>`;
  monitor.addEventListener("click", () => switchPage("run"));
  nav.appendChild(monitor);
  const combine = document.createElement("button");
  combine.type = "button";
  combine.className = `nav-item${ModelUI.active === "combine" ? " active" : ""}`;
  combine.innerHTML = `<span class="nav-index">⇄</span><span class="nav-title">Combine geometries</span>`;
  combine.addEventListener("click", () => switchPage("combine"));
  nav.appendChild(combine);
}

/** Keep the edited values and show page ID. */
function switchPage(id) {
  collectVisibleForm(false);
  ModelUI.active = id;
  if (id === "combine") send("CombineRefresh", {});
  renderNavigation();
  renderPage();
}

/** Show the run monitor or the form of the active settings group. */
function renderPage() {
  PhaseParamHelp.hide(true);
  byId("form-page").classList.toggle("active", !["run", "combine"].includes(ModelUI.active));
  byId("run-page").classList.toggle("active", ModelUI.active === "run");
  byId("combine-page").classList.toggle("active", ModelUI.active === "combine");
  if (ModelUI.active === "combine") {
    renderCombine();
    return;
  }
  if (ModelUI.active === "run") {
    renderProgress();
    renderLogs();
    return;
  }
  const group = visibleGroups().find(item => item.id === ModelUI.active) || visibleGroups()[0];
  if (!group) return;
  ModelUI.active = group.id;
  byId("aoi-map-panel").classList.toggle("hidden", group.id !== "aoi");
  const aoiSource = byId("aoi-source");
  aoiSource.innerHTML = "";
  aoiSource.classList.toggle("hidden", group.id !== "aoi");
  byId("section-kicker").textContent = group.kicker || "Configuration";
  byId("section-title").textContent = group.title || "";
  byId("section-subtitle").textContent = group.subtitle || "";
  const fields = asArray(ModelUI.schema.fields).filter(item => (item.group === "spatialModel" ? (ModelUI.config.projDim === "1D" ? "spatial1d" : "spatial2d") : item.group) === group.id);
  const relevant = fields.filter(isRelevant);
  byId("section-meta").textContent = `${relevant.length} control${relevant.length === 1 ? "" : "s"}`;
  const grid = byId("form-grid");
  const mapPanel=byId("aoi-map-panel");
  if (grid.contains(mapPanel)) grid.before(mapPanel);
  grid.innerHTML = "";
  let coordinateFields, coordinateSection;
  if (group.id === "custom") {
    const details = document.createElement("details");
    details.className = "custom-coordinates";
    details.id = "custom-coordinate-settings";
    const c = ModelUI.config;
    const explicitOrigin = value => value !== null && value !== undefined && value !== "" && Number.isFinite(Number(value));
    details.open = c.customCoordinates === "lonlat" || explicitOrigin(c.customOriginX) || explicitOrigin(c.customOriginY);
    details.innerHTML = '<summary>Coordinate settings · optional</summary><p>PHASE supplies coordinates automatically. Change these settings only if your model requires a specific coordinate system or coefficients defined relative to a known origin. Fixed coefficients must use the same units and origin as their original model.</p>';
    coordinateFields = document.createElement("div");
    coordinateFields.className = "form-grid";
    details.appendChild(coordinateFields);
    // Append after the basic model fields below.
    coordinateSection = details;
  }
  const sections = new Map();
  const covarianceDirection = id => {
    if (id === "temporalTrend" || id.startsWith("dtCov") || id.startsWith("tCovModel") || id.startsWith("correlationTime")) return "Temporal covariance";
    if (id.startsWith("dsCov") || id.startsWith("sCovModel") || id.startsWith("correlationSpace")) return "Spatial covariance";
    if (id === "correlationTolerance") return "Fit refinement · optional";
    return "";
  };
  const covariancePage = ["spatial1d", "spatial2d"].includes(group.id) && ModelUI.config.procType === "spatialSTC";
  function section(title,secondary=false) {
    const element = document.createElement("section");
    element.className = `covariance-section${secondary ? " secondary-section" : ""}`;
    const heading = document.createElement("h2"); heading.textContent = title;
    const controls = document.createElement("div"); controls.className = "form-grid";
    element.append(heading,controls); grid.appendChild(element); sections.set(title,controls);
    return controls;
  }
  if (covariancePage) {
    section("Temporal covariance").classList.add("covariance-controls");
    section("Spatial covariance").classList.add("covariance-controls");
    const refinement=section("Fit refinement · optional",true);
    const note=document.createElement("p");note.className="section-description wide";
    note.textContent="When a suggested correlation length is supplied, this percentage bounds how far the fit may refine it above or below that value. It applies to both temporal and spatial suggestions, also respecting each maximum. Empty suggestions keep the native automatic fit; this setting then has no effect.";
    refinement.appendChild(note);
  }
  if (group.id === "export") {
    section("Extrapolate PS");section("Interpolate query points");
  }
  if (group.id === "aoi") {
    // One persistent map: below the file path in shapefile mode, above the
    // coordinate fields in drawing mode. Moving it preserves tiles and zoom.
    if (ModelUI.config.flag_AOIbb) aoiSource.after(byId("aoi-map-panel"));
    byId("map-title").textContent=ModelUI.config.flag_AOIbb ? "Draw the modelling area" : "Check the selected shapefile";
    byId("map-description").textContent=ModelUI.config.flag_AOIbb
      ? "Draw a polygon around the PS to model. PHASE stores the shape and updates the bounding coordinates below."
      : "The shapefile boundary is shown on the satellite basemap. Pan, zoom or fit the AOI to check its location; the loaded geometry is kept unchanged.";
    for (const id of ["map-draw","map-finish","map-rectangle"]) byId(id).classList.toggle("hidden", !ModelUI.config.flag_AOIbb || id === "map-finish");
    if (!ModelUI.config.flag_AOIbb) ModelUI.aoiMap?.cancelDrawing();
  }
  fields.sort((a,b)=>{
    const order=id=> id === "customModelSource" ? -3 : id === "customExpression" || id === "customFunctionFile" ? -2 : id === "customParameters" ? -1 : 0;
    return order(a.id)-order(b.id);
  });
  fields.forEach(meta => {
    if (group.id === "aoi" && meta.id === "flag_AOIbb") {
      const source = document.createElement("div");
      source.className = "field-card wide";
      source.innerHTML = '<div class="field-label">AOI source</div>';
      source.firstElementChild.appendChild(modelHelpButton(meta));
      const row = document.createElement("div"); row.className = "choice-switch";
      row.setAttribute("role","group"); row.setAttribute("aria-label","AOI source");
      [[false,"Load shapefile"],[true,"Draw on map"]].forEach(([value,label]) => {
        const button = document.createElement("button"); button.type = "button";
        button.className = `button secondary${Boolean(ModelUI.config.flag_AOIbb) === value ? " selected" : ""}`;
        button.textContent = label;
        button.setAttribute("aria-pressed",String(Boolean(ModelUI.config.flag_AOIbb) === value));
        button.disabled = Boolean(ModelUI.state?.running);
        button.addEventListener("click",() => {
          collectVisibleForm(false); ModelUI.config.flag_AOIbb=value; localChange(); renderAll();
        });
        row.appendChild(button);
      });
      source.appendChild(row); aoiSource.appendChild(source);
      if (ModelUI.config.flag_AOIbb) aoiSource.appendChild(createFullPsExtentAction());
      aoiSource.appendChild(createImportAoiGridAction());
      return;
    }
    if (meta.id === "t0IN" && !ModelUI.config.filepathIN) return;
    if (group.id === "aoi" && !isRelevant(meta)) return;
    if (group.id === "custom" && !isRelevant(meta)) return;
    const card = createField(meta);
    if (!isRelevant(meta)) card.classList.add("inactive");
    if (coordinateFields && ["customCoordinates","customOriginX","customOriginY"].includes(meta.id)) {
      coordinateFields.appendChild(card);
      if (meta.id === "customCoordinates") card.classList.add("wide");
    } else if (covariancePage && covarianceDirection(meta.id)) {
      sections.get(covarianceDirection(meta.id)).appendChild(card);
      if (meta.id === "temporalTrend") card.classList.add("covariance-check");
    } else if (group.id === "export") {
      sections.get(meta.id === "flag_PSinterp" ? "Extrapolate PS" : "Interpolate query points").appendChild(card);
    } else {
      grid.appendChild(card);
      if (group.id === "aoi" && meta.id === "filepathAOI") grid.appendChild(byId("aoi-map-panel"));
    }
  });
  if (covariancePage) {
    for (const [title,controls] of sections) {
      if (!title.endsWith("covariance")) continue;
      const rank=id=> /CovModel/.test(id) ? 0 : /Cov_method/.test(id) ? 1 : /^(dtCov|dsCov)_STC/.test(id) ? 2 : id === "temporalTrend" ? 5 : id.endsWith("Max") ? 4 : 3;
      [...controls.children].sort((a,b)=>rank(a.dataset.field)-rank(b.dataset.field)).forEach(card=>controls.appendChild(card));
    }
  }
  if (group.id === "custom") {
    grid.appendChild(coordinateSection);
    const button = document.createElement("button");
    button.type = "button";
    button.className = "browse-button model-preview";
    button.textContent = "Preview model at current parameter values";
    const explanation=document.createElement("p");explanation.className="section-description wide";
    explanation.textContent="Preview plots the model at illustrative positions using fixed values or initial estimates. It does not fit parameters or run the modelling pipeline.";
    button.disabled = Boolean(ModelUI.state?.running);
    button.addEventListener("click", () => { collectVisibleForm(false); send("PreviewCustomModel", payload()); });
    grid.append(button,explanation);
  }
  renderContextNote(group.id);
  const groups = visibleGroups();
  const index = groups.findIndex(item => item.id === group.id);
  byId("previous-section").disabled = index <= 0;
  const last = index === groups.length - 1;
  byId("next-section").textContent = last ? "Start modeling" : "Next";
  byId("next-section").disabled = index < 0 || (last && (ModelUI.state?.running || ModelUI.state?.status === "error"));
  if (group.id === "aoi") window.setTimeout(() => ModelUI.aoiMap?.queueRender(),30);
}

/** Explanatory note above the fields of some groups. */
function renderContextNote(groupId) {
  const note = byId("context-note");
  let message = "";
  if (groupId === "processing") {
    message = `${processingLabel()} · ${ModelUI.config.projDim || "1D"} project`;
  } else if (groupId === "custom") {
    message = "PHASE supplies PS and output coordinates and acquisition times. By default x and y are metres from the selected PS centre, and t is days from the first acquisition. Define your model and parameters. PHASE automatically validates an additional residual mean field in space and time; choose below whether to restore its contribution in predictions.";
  } else if (groupId === "spatial1d" || groupId === "spatial2d") {
    message = ModelUI.config.procType === "spatialDET"
      ? "Showing deterministic spline controls for the selected project dimension."
      : "Showing stochastic covariance controls for the selected project dimension.";
  }
  if (groupId === "custom") {
    const advanced = [];
    if (ModelUI.config.customResidualMean === "constant") advanced.push("estimated residual offset");
    if (String(ModelUI.config.customParameterCovariance || "[]").replace(/\s/g, "") !== "[]") advanced.push("assigned parameter covariance");
    if (advanced.length) message += ` Saved profile retains: ${advanced.join(" and ")}.`;
  }
  note.textContent = message;
  note.classList.toggle("hidden", !message);
}

/** Field card: label, unit, control, optional Browse button and description. */
function createField(meta) {
  if (meta.id === "t0IN" && ModelUI.state?.datedInput) {
    const date = document.createElement("p");
    date.textContent = `Reference date: ${ModelUI.config.t0IN}, from the export `;
    date.appendChild(modelHelpButton(meta));
    return date;
  }
  const card = document.createElement("div");
  card.className = `field-card${meta.type === "path" ? " wide" : ""}`;
  if (meta.id === "flag_AOIbb" || meta.type === "multiline") card.classList.add("wide");
  if (["customModelSource","customCoordinates"].includes(meta.id)) card.classList.add("wide");
  const role = pairRole(meta.id);
  if (role) card.classList.add(`pair-${role}`);
  const covarianceRole = covarianceModelRole(meta.id);
  if (covarianceRole) card.classList.add("covariance-model", covarianceRole);
  if (["lonMinAOI", "latMinAOI"].includes(meta.id)) card.classList.add("bounds-left");
  if (["lonMaxAOI", "latMaxAOI"].includes(meta.id)) card.classList.add("bounds-right");
  card.dataset.field = meta.id;
  const header = document.createElement("div");
  header.className = "field-label-row";
  header.innerHTML = `<label class="field-label" for="field-${escapeAttribute(meta.id)}">${escapeHtml(meta.label)}</label>` +
    `<span class="field-unit">${escapeHtml(meta.unit || "")}</span>`;
  header.querySelector("label").after(modelHelpButton(meta));
  card.appendChild(header);
  const row = document.createElement("div");
  row.className = meta.browse ? "control-row path-control" : "control-row";
  const control = createControl(meta);
  if (meta.browse && !control.placeholder) control.placeholder = "Not set";
  row.appendChild(control);
  if (meta.browse) {
    const browse = document.createElement("button");
    browse.type = "button";
    browse.className = "browse-button";
    browse.textContent = "Browse…";
    browse.disabled = Boolean(ModelUI.state?.running);
    browse.addEventListener("click", () => {
      collectVisibleForm(false);
      send("Browse", { field: meta.id, config: { ...ModelUI.config } });
    });
    row.appendChild(browse);
  }
  card.appendChild(row);
  const description = document.createElement("div");
  description.className = "field-description";
  description.textContent = (meta.id === "filepathIN" && ModelUI.state?.inputSource) || meta.description || "";
  card.appendChild(description);
  return card;
}

/** Card that asks MATLAB for a padded AOI around every valid PS. */
function createFullPsExtentAction() {
  const card = document.createElement("div");
  card.className = "field-card wide aoi-extent-card";
  const copy = document.createElement("div");
  copy.innerHTML = `<strong>Use the complete PS area</strong><span>Estimate a padded bounding box from every valid PS coordinate in the selected displacement file.</span>`;
  const button = document.createElement("button");
  button.type = "button";
  button.className = "button secondary";
  button.textContent = "Select full PS extent";
  button.disabled = Boolean(ModelUI.state?.running) || !textValue(ModelUI.config.filepathIN);
  button.addEventListener("click", () => {
    collectVisibleForm(false);
    send("EstimatePsBounds", payload());
  });
  card.append(copy, button);
  return card;
}

/** Card that copies the AOI, dimension and grid resolutions of another project. */
function createImportAoiGridAction() {
  const card = document.createElement("div");
  card.className = "field-card wide aoi-extent-card";
  const copy = document.createElement("div");
  copy.innerHTML = `<strong>Use the AOI and grid of another project</strong><span>AOI and grid are shared by all tracks of this project. To copy them from another PHASE project, choose its main folder.</span>`;
  const button = document.createElement("button");
  button.type = "button";
  button.className = "button secondary";
  button.textContent = "Choose project…";
  button.disabled = Boolean(ModelUI.state?.running);
  button.addEventListener("click", () => {
    collectVisibleForm(false);
    send("ImportAoiGrid", payload());
  });
  card.append(copy, button);
  return card;
}

/** Input control for a field: dedicated editors, toggle, choice, number, date or text. */
function createControl(meta) {
  if (meta.id === "customParameters") return createCustomParameterEditor(meta);
  if (meta.id === "queryPoints") return createQueryPointEditor(meta);
  if (meta.id === "customModelSource") {
    const row=document.createElement("div");row.className="source-switch";
    [["expression","Enter expression"],["function","Load MATLAB function (.m)"]].forEach(([value,label])=>{
      const button=document.createElement("button");button.type="button";
      button.className=`button ${ModelUI.config.customModelSource === value ? "primary" : "secondary"}`;
      button.textContent=label;button.setAttribute("aria-pressed",String(ModelUI.config.customModelSource === value));
      button.disabled=Boolean(ModelUI.state?.running);
      button.addEventListener("click",()=>{collectVisibleForm(false);ModelUI.config.customModelSource=value;localChange();renderAll();});
      row.appendChild(button);
    });
    return row;
  }
  const value = ModelUI.config[meta.id];
  if (meta.type === "boolean") {
    const wrap = document.createElement("div");
    wrap.className = "toggle-wrap";
    const toggle = document.createElement("button");
    toggle.type = "button";
    toggle.id = `field-${meta.id}`;
    toggle.className = `toggle${value ? " on" : ""}`;
    toggle.dataset.configField = meta.id;
    toggle.dataset.controlType = "boolean";
    toggle.setAttribute("role", "switch");
    toggle.setAttribute("aria-checked", String(Boolean(value)));
    toggle.disabled = Boolean(ModelUI.state?.running);
    const state = document.createElement("span");
    state.className = "toggle-state";
    state.textContent = value ? "Enabled" : "Disabled";
    toggle.addEventListener("click", () => {
      const next = toggle.getAttribute("aria-checked") !== "true";
      toggle.setAttribute("aria-checked", String(next));
      toggle.classList.toggle("on", next);
      state.textContent = next ? "Enabled" : "Disabled";
      ModelUI.config[meta.id] = next;
      localChange();
      if (dependencyDriver(meta.id)) renderAll();
    });
    wrap.append(toggle, state);
    return wrap;
  }

  let control;
  if (meta.type === "select") {
    control = document.createElement("select");
    const options = asArray(meta.options);
    const labels = asArray(meta.optionLabels);
    options.forEach((option, index) => {
      const node = document.createElement("option");
      node.value = textValue(option);
      node.textContent = textValue(labels[index] ?? option);
      control.appendChild(node);
    });
    // Keep an old unsupported spatial kernel visible until explicitly changed.
    if (meta.id === "sCovModel_STC2D" && !options.includes(value) && textValue(value)) {
      const node = document.createElement("option");
      node.value = textValue(value);
      node.textContent = "Unavailable in 2D · choose Gaussian or Exponential";
      node.disabled = true;
      control.appendChild(node);
    }
    control.value = textValue(value);
  } else if (meta.type === "multiline") {
    control = document.createElement("textarea");
    control.rows = meta.id === "customParameters" ? 5 : 3;
    control.value = textValue(value);
    control.spellcheck = false;
  } else {
    control = document.createElement("input");
    if (meta.type === "number") {
      control.type = "text";
      control.inputMode = "decimal";
      control.value = numberValue(value);
    } else if (meta.type === "date") {
      control.type = "date";
      control.value = dateInputValue(value);
    } else {
      control.type = "text";
      control.value = textValue(value);
      control.spellcheck = false;
    }
  }
  control.id = `field-${meta.id}`;
  control.className = "control";
  control.dataset.configField = meta.id;
  control.dataset.controlType = meta.type;
  control.disabled = Boolean(ModelUI.state?.running);
  control.addEventListener("change", () => {
    collectControl(control);
    localChange();
    if (dependencyDriver(meta.id)) renderAll();
  });
  control.addEventListener("input", () => {
    collectControl(control);
    // Only an actual edit to a geographic bound changes a polygon to a rectangle.
    if (["lonMinAOI","lonMaxAOI","latMinAOI","latMaxAOI"].includes(meta.id)) {
      ModelUI.config.aoi_polygon_lonlat = [];
    }
    localChange(false);
  });
  return control;
}

/** True for fields whose value changes which other fields are relevant. */
function dependencyDriver(id) {
  return [
    "flag_AOIbb", "projDim", "procType", "varNoise_method", "coll_proc",
    "deterministicModelMode", "queryPointSource",
    "num_spl_method", "lambda_method", "detrendMethod", "flag_tsExtr",
    "min_period_days_method", "max_period_days_method", "min_coll_snr_method",
    "min_coll_corr_samples_method", "spline_min_knot_intervals_method",
    "spline_max_fraction_method", "dtCov_method_STC1D",
    "dsCov_method_STC1D", "dtCov_method_STC2D", "dsCov_method_STC2D",
    "varNoise_DET1D", "num_spl_method_DET1D", "lambda_method_DET1D",
    "varNoise_DET2D", "num_spl_method_DET2D", "lambda_method_DET2D",
  ].includes(id);
}

/** Whether a field applies to the current settings. */
function isRelevant(meta) {
  const c = ModelUI.config;
  const spatial = ["spatialDET", "spatialSTC"].includes(c.procType);
  const needsInterpolationGrid = c.procType !== "temporal";
  const deterministic = c.procType === "spatialDET";
  const stochastic = c.procType === "spatialSTC";
  const custom = c.deterministicModelMode === "custom";
  const rules = {
    deterministicModelMode: spatial,
    customExpression: c.customModelSource !== "function",
    customFunctionFile: c.customModelSource === "function",
    temporalTrend: spatial && !custom,
    correlationSpace: stochastic, correlationSpaceMax: stochastic,
    correlationTime: stochastic, correlationTimeMax: stochastic,
    correlationTolerance: stochastic,
    customMemoryGB: stochastic && custom,
    filepathAOI: !c.flag_AOIbb,
    lonMinAOI: Boolean(c.flag_AOIbb), lonMaxAOI: Boolean(c.flag_AOIbb),
    latMinAOI: Boolean(c.flag_AOIbb), latMaxAOI: Boolean(c.flag_AOIbb),
    minMonths: spatial,
    cline_resolution: needsInterpolationGrid && c.projDim === "1D",
    grid_resolution: needsInterpolationGrid && c.projDim === "2D",
    step_t_ST: spatial,
    varNoise_manual: c.varNoise_method === "manual",
    coherence_dir: c.varNoise_method === "coherence",
    constellation: c.varNoise_method === "coherence",
    num_looks: c.varNoise_method === "coherence",
    coll_step_est: c.coll_proc === "prediction",
    min_coll_snr: c.min_coll_snr_method === "manual",
    min_coll_corr_samples: c.min_coll_corr_samples_method === "manual",
    spline_method: c.num_spl_method === "auto",
    num_spl_manual: c.num_spl_method === "manual",
    lambda_manual: c.lambda_method === "manual",
    min_period_days: c.min_period_days_method === "manual",
    max_period_days: c.max_period_days_method === "manual",
    spline_min_knot_intervals: c.spline_min_knot_intervals_method === "manual",
    spline_max_fraction: c.spline_max_fraction_method === "manual",
    detrendMethod: spatial && !custom, polyDegreeST: spatial && !custom,
    useInclinedMeansST: spatial && !custom && c.detrendMethod === "residualAtm",
    queryPointSource: Boolean(c.flag_tsExtr),
    queryPoints: Boolean(c.flag_tsExtr) && c.queryPointSource === "manual",
    filepath_EXTR: Boolean(c.flag_tsExtr) && c.queryPointSource !== "manual",
    dtCov_STC1D: stochastic && c.dtCov_method_STC1D === "manual",
    dsCov_STC1D: stochastic && c.dsCov_method_STC1D === "manual",
    dtCov_STC2D: stochastic && c.dtCov_method_STC2D === "manual",
    dsCov_STC2D: stochastic && c.dsCov_method_STC2D === "manual",
    varNoise_manual_DET1D: deterministic && c.varNoise_DET1D === "manual",
    spline_method_DET1D: deterministic && c.num_spl_method_DET1D === "auto",
    num_spl_row_manual_DET1D: deterministic && c.num_spl_method_DET1D === "manual",
    num_spl_col_manual_DET1D: deterministic && c.num_spl_method_DET1D === "manual",
    lambda_manual_DET1D: deterministic && c.lambda_method_DET1D === "manual",
    varNoise_manual_DET2D: deterministic && c.varNoise_DET2D === "manual",
    spline_method_DET2D: deterministic && c.num_spl_method_DET2D === "auto",
    num_spl_row_manual_DET2D: deterministic && c.num_spl_method_DET2D === "manual",
    num_spl_col_manual_DET2D: deterministic && c.num_spl_method_DET2D === "manual",
    num_spl_t_manual_DET2D: deterministic && c.num_spl_method_DET2D === "manual",
    lambda_manual_DET2D: deterministic && c.lambda_method_DET2D === "manual",
  };
  if (Object.prototype.hasOwnProperty.call(rules, meta.id)) return rules[meta.id];
  if (meta.group === "spatial1d") {
    if (meta.id.includes("_STC1D") || meta.id.includes("CovModel_STC1D")) return stochastic;
    return deterministic;
  }
  if (meta.group === "spatial2d") {
    if (meta.id.includes("_STC2D") || meta.id.includes("CovModel_STC2D")) return stochastic;
    return deterministic;
  }
  return true;
}

/** "method" or "value" for fields laid out as method/value pairs, else "". */
function pairRole(id) {
  const methods = new Set([
    "varNoise_method", "coll_proc", "num_spl_method", "lambda_method",
    "min_period_days_method", "max_period_days_method", "min_coll_snr_method",
    "min_coll_corr_samples_method", "spline_min_knot_intervals_method",
    "spline_max_fraction_method", "dtCov_method_STC1D",
    "dsCov_method_STC1D", "dtCov_method_STC2D", "dsCov_method_STC2D",
    "varNoise_DET1D", "num_spl_method_DET1D", "lambda_method_DET1D",
    "varNoise_DET2D", "num_spl_method_DET2D", "lambda_method_DET2D",
  ]);
  const values = new Set([
    "varNoise_manual", "coherence_dir", "coll_step_est",
    "spline_method", "num_spl_manual", "lambda_manual",
    "min_period_days", "max_period_days", "min_coll_snr", "min_coll_corr_samples",
    "spline_min_knot_intervals", "spline_max_fraction",
    "dtCov_STC1D", "dsCov_STC1D", "dtCov_STC2D", "dsCov_STC2D",
    "varNoise_manual_DET1D", "spline_method_DET1D",
    "num_spl_row_manual_DET1D", "num_spl_col_manual_DET1D",
    "lambda_manual_DET1D",
    "varNoise_manual_DET2D", "spline_method_DET2D",
    "num_spl_row_manual_DET2D", "num_spl_col_manual_DET2D",
    "num_spl_t_manual_DET2D", "lambda_manual_DET2D",
  ]);
  if (methods.has(id)) return "method";
  if (values.has(id)) return "value";
  return "";
}

/** Layout class of the temporal and spatial covariance-model fields. */
function covarianceModelRole(id) {
  if (["tCovModel_STC1D", "tCovModel_STC2D"].includes(id)) return "covariance-temporal";
  if (["sCovModel_STC1D", "sCovModel_STC2D"].includes(id)) return "covariance-spatial";
  return "";
}

/** Copy the visible form values into ModelUI.config; NOTIFY tells MATLAB. */
function collectVisibleForm(notify = true) {
  document.querySelectorAll("[data-config-field]").forEach(collectControl);
  if (notify) localChange();
}

/** Copy one control value into ModelUI.config, with dependent resets. */
function collectControl(control) {
  const id = control.dataset.configField;
  const type = control.dataset.controlType;
  if (!id) return;
  if (type === "boolean") {
    ModelUI.config[id] = control.getAttribute("aria-checked") === "true";
  } else if (type === "number") {
    ModelUI.config[id] = control.value.trim() === "" ? null : Number(control.value);
  } else {
    ModelUI.config[id] = control.value;
  }
  if (id === "procType" && !["spatialDET", "spatialSTC"].includes(control.value)) {
    ModelUI.config.deterministicModelMode = "automatic";
  }

}

/** Table editor of the query points, stored as JSON in a hidden field. */
function createQueryPointEditor(meta) {
  const wrapper = document.createElement("div");
  wrapper.className = "custom-parameter-editor";
  const storage = document.createElement("textarea");storage.hidden = true;
  storage.dataset.configField = meta.id;storage.dataset.controlType = "text";
  storage.value = textValue(ModelUI.config[meta.id]) || "[]";
  let points;
  try { points = JSON.parse(storage.value); if (!Array.isArray(points)) throw Error(); }
  catch { storage.hidden = false; storage.className = "control";
    storage.addEventListener("input",()=>{collectControl(storage);localChange(false);});
    wrapper.appendChild(storage);return wrapper; }
  const table = document.createElement("table");table.className = "custom-parameter-table";
  const header = table.createTHead().insertRow();
  ["Station ID","Longitude [°]","Latitude [°]",""].forEach(label=>{
    const th=document.createElement("th");th.textContent=label;header.appendChild(th);
  });
  const body=table.createTBody();
  const save=()=>{storage.value=JSON.stringify(points);ModelUI.config[meta.id]=storage.value;localChange(false);};
  const draw=()=>{
    body.replaceChildren();
    points.forEach((p,index)=>{
      const row=body.insertRow();
      ["id","longitude","latitude"].forEach(key=>{
        const input=document.createElement("input");input.className="control";input.type="text";
        input.value=p[key]==null?"":String(p[key]);input.disabled=Boolean(ModelUI.state?.running);
        input.setAttribute("aria-label",`${key} for query point ${index+1}`);
        if(key!=="id")input.inputMode="decimal";
        input.addEventListener("input",()=>{
          p[key]=key==="id"?input.value.trim():input.value.trim()===""?null:Number(input.value);save();
        });
        row.insertCell().appendChild(input);
      });
      const remove=document.createElement("button");remove.type="button";
      remove.className="browse-button";remove.textContent="Remove";remove.disabled=Boolean(ModelUI.state?.running);
      remove.addEventListener("click",()=>{points.splice(index,1);save();draw();});
      row.insertCell().appendChild(remove);
    });
  };
  const add=document.createElement("button");add.type="button";add.className="browse-button";
  add.textContent="+ Add point";add.disabled=Boolean(ModelUI.state?.running);
  add.addEventListener("click",()=>{
    let n=points.length+1;while(points.some(p=>p.id===`q${n}`))n++;
    points.push({id:`q${n}`,longitude:null,latitude:null});save();draw();
  });
  draw();wrapper.append(storage,table,add);return wrapper;
}

/** Table editor of the custom-model parameters, stored as JSON in a hidden field. */
function createCustomParameterEditor(meta) {
  const wrapper = document.createElement("div");
  wrapper.className = "custom-parameter-editor";
  const storage = document.createElement("textarea");
  storage.hidden = true;
  storage.dataset.configField = meta.id;
  storage.dataset.controlType = "text";
  storage.value = textValue(ModelUI.config[meta.id]);
  let parameters;
  try {
    parameters = JSON.parse(storage.value);
    if (!Array.isArray(parameters)) throw new Error("Expected an array");
  } catch {
    storage.hidden = false;
    storage.className = "control";
    storage.rows = 5;
    storage.addEventListener("input", () => { collectControl(storage); localChange(false); });
    wrapper.appendChild(storage);
    return wrapper;
  }
  const table = document.createElement("table");
  table.className = "custom-parameter-table";
  const head = table.createTHead().insertRow();
  ["Name", "Value / initial value", "Estimate", "Lower bound", "Upper bound", "Std (fixed)", ""].forEach(label => {
    const th = document.createElement("th"); th.textContent = label; head.appendChild(th);
  });
  const body = table.createTBody();
  const save = () => {
    storage.value = JSON.stringify(parameters);
    ModelUI.config[meta.id] = storage.value;
    localChange(false);
  };
  const drawRows = () => {
    body.replaceChildren();
    parameters.forEach((p, index) => {
      const row = body.insertRow();
      ["name", "value", "estimate", "lower", "upper", "std"].forEach(key => {
        const input = document.createElement("input");
        input.className = "control";
        input.disabled = Boolean(ModelUI.state?.running);
        input.setAttribute("aria-label", `${key} for parameter ${index + 1}`);
        if (key === "estimate") { input.type = "checkbox"; input.checked = p.estimate === true; }
        else { input.type = "text"; input.value = p[key] == null ? "" : String(p[key]); }
        input.addEventListener("change", () => {
          p[key] = key === "estimate" ? input.checked : key === "name" ? input.value.trim()
            : input.value.trim() === "" ? null : Number(input.value);
          if (key === "estimate" && p.estimate) p.std = null;
          save();
          if (key === "estimate") drawRows();
        });
        row.insertCell().appendChild(input);
      });
      const remove = document.createElement("button");
      remove.type = "button"; remove.className = "browse-button"; remove.textContent = "Remove";
      remove.disabled = Boolean(ModelUI.state?.running);
      remove.addEventListener("click", () => { parameters.splice(index, 1); save(); drawRows(); });
      row.insertCell().appendChild(remove);
    });
  };
  drawRows();
  const add = document.createElement("button");
  add.type = "button"; add.className = "browse-button"; add.textContent = "+ Add parameter";
  add.disabled = Boolean(ModelUI.state?.running);
  add.addEventListener("click", () => {
    let number = parameters.length + 1;
    while (parameters.some(p => p.name === `p${number}`)) number++;
    parameters.push({ name: `p${number}`, value: 1, estimate: true }); save(); drawRows();
  });
  wrapper.append(storage, table, add);
  return wrapper;
}

/** Mark the settings as unsaved; NOTIFY sends them to MATLAB. */
function localChange(notify = true) {
  ModelUI.localDirty = true;
  if (ModelUI.state) {
    ModelUI.state.dirty = true;
    if (!ModelUI.state.running) {
      ModelUI.state.status = "idle";
      ModelUI.state.statusDetail = "Unsaved changes";
    }
  }
  renderStatus();
  if (notify) send("Changed", payload());
}

/** Send the settings to MATLAB for saving. */
function save() {
  collectVisibleForm(false);
  send("Save", payload());
}

/** Send the settings and start modelling; show the run monitor. */
function start() {
  collectVisibleForm(false);
  ModelUI.active = "run";
  renderNavigation();
  renderPage();
  send("Start", payload());
}

/** Settings payload sent to MATLAB. */
function payload() { return { config: { ...ModelUI.config } }; }

/** Status indicator and button states. */
function renderStatus() {
  const state = ModelUI.state || {};
  const status = state.status || "idle";
  byId("status-dot").className = `status-dot ${status}`;
  byId("status-title").textContent = status === "idle" && (state.dirty || ModelUI.localDirty)
    ? "Unsaved" : status;
  byId("status-detail").textContent = state.statusDetail || "Waiting for MATLAB";
  byId("dirty-banner").classList.toggle("hidden", !(state.dirty || ModelUI.localDirty));
  const running = Boolean(state.running);
  byId("load-button").disabled = running;
  byId("save-button").disabled = running;
  byId("start-button").disabled = running || status === "error";
  byId("stop-button").disabled = !running;
}

/** AOI map: drawn polygon or AOI shapefile, PS footprints; zoom when the AOI changes. */
function renderMap() {
  if (!ModelUI.aoiMap || !ModelUI.state?.map) return;
  const polygon = ModelUI.config.flag_AOIbb ? matrix(ModelUI.state.map.polygon?.length
    ? ModelUI.state.map.polygon
    : ModelUI.config.aoi_polygon_lonlat) : [];
  const footprints = asArray(ModelUI.state.map.footprints);
  ModelUI.aoiMap.setData({
    coastlines: asArray(ModelUI.state.map.coastlines),
    footprints,
    polygon,
  });
  const selectedFootprints = footprints.filter(item => Boolean(item?.selected) && (ModelUI.config.flag_AOIbb || String(item?.id).startsWith("aoi-shapefile-")));
  const selectedPoints = selectedFootprints.flatMap(item => matrix(item?.coordinates));
  const visibleAoi = polygon.length ? polygon : selectedPoints;
  const signature = JSON.stringify(visibleAoi);
  if (signature && signature !== "[]" && signature !== ModelUI.mapAoiSignature) {
    ModelUI.mapAoiSignature = signature;
    window.setTimeout(() => {
      if (polygon.length) ModelUI.aoiMap?.fitBounds(polygon,false);
      else ModelUI.aoiMap?.fitToFootprints(false);
    },30);
  }
  updateMapMeta(visibleAoi, selectedFootprints.length);
}

/** Reload the basemap tiles MATLAB has cached. */
function handleMapTilesReady(data) {
  ModelUI.aoiMap?.retryTiles(asArray(data?.keys));
}

/** Store the AOI drawn on the map (polygon and bounding box) and send it to MATLAB. */
function handleMapPolygon(polygon) {
  const closed = closePolygon(polygon);
  if (closed.length < 4) return;
  const lons = closed.map(point => Number(point[0]));
  const lats = closed.map(point => Number(point[1]));
  const bbox = {
    minLon: Math.min(...lons), maxLon: Math.max(...lons),
    minLat: Math.min(...lats), maxLat: Math.max(...lats),
  };
  ModelUI.config.flag_AOIbb = true;
  ModelUI.config.aoi_polygon_lonlat = closed;
  ModelUI.config.lonMinAOI = bbox.minLon;
  ModelUI.config.lonMaxAOI = bbox.maxLon;
  ModelUI.config.latMinAOI = bbox.minLat;
  ModelUI.config.latMaxAOI = bbox.maxLat;
  for (const id of ["lonMinAOI","lonMaxAOI","latMinAOI","latMaxAOI"]) {
    const field = byId(`field-${id}`);
    if (field) field.value = ModelUI.config[id];
  }
  localChange(false);
  updateMapMeta(closed);
  send("MapAoiChanged", { polygon: closed, bbox });
}

/** Draw the AOI rectangle given by the bounding-box fields. */
function useCoordinateRectangle() {
  collectVisibleForm(false);
  const values = ["lonMinAOI","lonMaxAOI","latMinAOI","latMaxAOI"]
    .map(name => Number(ModelUI.config[name]));
  if (!values.every(Number.isFinite) || values[0] >= values[1] || values[2] >= values[3]) return;
  const polygon = closePolygon([
    [values[0],values[2]],[values[1],values[2]],
    [values[1],values[3]],[values[0],values[3]],
  ]);
  ModelUI.aoiMap.setPolygon(polygon,true);
  handleMapPolygon(polygon);
}

/** Bounding box and vertex (or part) count under the AOI map. */
function updateMapMeta(polygon, partCount = 1) {
  const points = matrix(polygon);
  if (!points.length) {
    byId("map-bbox").textContent = ModelUI.config.flag_AOIbb ? "No AOI drawn" : "Select a readable AOI shapefile";
    byId("map-vertices").textContent = "—";
    return;
  }
  const lons = points.map(point => point[0]), lats = points.map(point => point[1]);
  byId("map-bbox").textContent = `${Math.min(...lons).toFixed(6)}, ${Math.min(...lats).toFixed(6)} → ${Math.max(...lons).toFixed(6)}, ${Math.max(...lats).toFixed(6)}`;
  byId("map-vertices").textContent = partCount > 1
    ? `${partCount} polygon parts`
    : `${Math.max(0,points.length-1)} vertices`;
}

/** Progress bars, phase and elapsed time (extrapolated while running). */
function renderProgress() {
  const progress = ModelUI.state?.progress || { percentage: 0, phase: "Ready", elapsedSeconds: 0 };
  const percentage = Math.max(0, Math.min(100, Number(progress.percentage) || 0));
  let elapsed = Number(progress.elapsedSeconds) || 0;
  if (ModelUI.state?.running) elapsed += (Date.now() - ModelUI.clockReceivedAt) / 1000;
  byId("sidebar-progress").style.width = `${percentage}%`;
  byId("sidebar-progress-label").textContent = progress.phase || "Model ready";
  byId("summary-processing").textContent = processingLabel() || "—";
  byId("summary-dimension").textContent = ModelUI.config.projDim || "1D";
  const status = ModelUI.state?.running ? "running" : (ModelUI.state?.status || "idle");
  runMonitor()?.setStatus({
    status,
    title: status === "running" ? progress.phase || "Modelling" : undefined,
    phase: status === "running" ? "" : (["error", "stopped"].includes(status) ? ModelUI.state?.statusDetail : ""),
    percentage: status === "success" ? 100 : percentage,
    elapsedSeconds: status === "idle" && !elapsed ? NaN : elapsed,
  });
}

/** Readable name of the selected processing type. */
function processingLabel() {
  const labels = {
    temporal: "Temporal",
    "temporal&NNI": "Temporal + NNI",
    spatialDET: "Spatio-temporal deterministic",
    spatialSTC: "Spatio-temporal stochastic",
  };
  return labels[ModelUI.config.procType] || textValue(ModelUI.config.procType);
}

/** The shared run monitor of the run page (created on first use). */
function runMonitor() {
  if (!ModelUI.monitor) ModelUI.monitor = PhaseRunMonitor.attach(byId("run-page"));
  return ModelUI.monitor;
}

/** Keep the last 800 log entries; redraw unless the live diary is shown. */
function appendLog(entry) {
  if (!entry) return;
  ModelUI.logs.push(entry);
  if (ModelUI.logs.length > 800) ModelUI.logs = ModelUI.logs.slice(-800);
  if (!ModelUI.liveLines.length) renderLogs();
}

/** Rebuild the console from the live MATLAB diary, or from the app log. */
function renderLogs() {
  runMonitor()?.setEntries(ModelUI.liveLines.length ? ModelUI.liveLines : ModelUI.logs);
}

/** Poll the MATLAB diary every 500 ms while running; read it once more at the end. */
function syncLiveLogPolling() {
  const url = ModelUI.state?.liveLogUrl;
  if (!url) {
    window.clearInterval(ModelUI.liveTimer);
    ModelUI.liveTimer = null;
    return;
  }
  if (ModelUI.state?.running && !ModelUI.liveTimer) {
    pollLiveLog();
    ModelUI.liveTimer = window.setInterval(pollLiveLog, 500);
  } else if (!ModelUI.state?.running && ModelUI.liveTimer) {
    window.clearInterval(ModelUI.liveTimer);
    ModelUI.liveTimer = null;
    pollLiveLog();
    window.setTimeout(pollLiveLog, 350);
  }
}

/** Fetch the diary file and show its lines. */
async function pollLiveLog() {
  const url = ModelUI.state?.liveLogUrl;
  if (!url) return;
  try {
    const response = await fetch(`${url}?v=${Date.now()}`, { cache: "no-store" });
    if (!response.ok) return;
    const raw = await response.text();
    if (url !== ModelUI.state?.liveLogUrl) return;
    if (raw === ModelUI.liveRaw) return;
    ModelUI.liveRaw = raw;
    ModelUI.liveLines = raw
      .replace(/\u001b\[[0-9;]*m/g, "")
      .split(/\r?\n/)
      .map(line => line.trimEnd())
      .filter(line => line.trim().length > 0);
    renderLogs();
  } catch (_) {
    // The diary file appears only after Start.
  }
}

/** Combine geometries page: chosen model results, checks and settings. */
function renderCombine() {
  const combine = ModelUI.state?.combine || {};
  const rows = asArray(combine.rows);
  const report = combine.report || {};
  const running = Boolean(ModelUI.state?.running);
  const count = Number(combine.selectedCount || 0);
  byId("combine-meta").textContent = count === 1 ? "1 selected model" : `${count} selected models`;
  const list = byId("combine-models");
  list.replaceChildren();
  if (!rows.length) {
    list.innerHTML = '<li class="combine-empty">No model results available.</li>';
  }
  rows.forEach(model => {
    const item = document.createElement("li");
    item.className = "combine-item";
    item.classList.toggle("selected", model.selected);
    const button = document.createElement("button");
    button.type = "button";
    button.className = "combine-select";
    button.disabled = running || Boolean(model.reason);
    button.setAttribute("aria-pressed", String(Boolean(model.selected)));
    const orbit = String(model.orbit || "");
    button.innerHTML = `<span class="orbit-badge ${escapeAttribute(orbit)}">${orbit === "descending" ? "DSC" : orbit === "ascending" ? "ASC" : "—"}</span>
      <span class="combine-item-main"><strong>${escapeHtml(model.label)}</strong>
      <span>${escapeHtml(model.detail)}</span>
      ${model.reason ? `<span class="combine-reason">${escapeHtml(model.reason)}</span>` : ""}</span>
      ${model.selected ? '<span class="selection-mark" aria-hidden="true">✓</span>' : ""}`;
    button.addEventListener("click", () => model.selected
      ? send("CombineRemove", {index: model.index})
      : send("CombineAdd", {folder: model.folder}));
    item.appendChild(button);
    if (model.selected) {
      const field = document.createElement("div");
      field.className = "combine-look-side";
      const side = document.createElement("select");
      side.className = "control";
      side.setAttribute("aria-label", `Look side for ${model.label}`);
      side.innerHTML = '<option value="">Confirm look side…</option><option value="right">Right-looking</option><option value="left">Left-looking</option>';
      side.value = model.lookSideVerified ? model.lookSide : "";
      side.options[0].disabled = true;
      side.disabled = running;
      side.addEventListener("change", () => send("CombineLookSide", {index:model.index,side:side.value}));
      field.appendChild(side);
      item.appendChild(field);
    }
    list.appendChild(item);
  });
  const lookNote = byId("combine-look-note");
  lookNote.classList.toggle("hidden", count === 0);
  const messages = byId("combine-messages");
  messages.innerHTML = "";
  if (ModelUI.combineSettingsError) {
    const error = document.createElement("li");
    error.className = "error";
    error.textContent = ModelUI.combineSettingsError;
    messages.appendChild(error);
  }
  const entries = asArray(report.messages);
  if (!entries.length) {
    messages.insertAdjacentHTML("beforeend", `<li class="info">Select two models to check their compatibility.</li>`);
  }
  entries.forEach(entry => {
    const item = document.createElement("li");
    item.className = entry.level;
    item.textContent = entry.text;
    messages.appendChild(item);
  });
  byId("combine-mode").textContent = report.mode ? (report.mode === "3D" ? "East, north, up" : "East and up") : "";
  byId("combine-run").disabled = running || !report.ok || Boolean(ModelUI.combineSettingsError);
  const allowed = Boolean(combine.allowDifferentReference);
  byId("combine-reference-row").classList.toggle("hidden", !(report.referenceDiffers || allowed));
  byId("combine-reference").checked = allowed;
  byId("combine-reference").disabled = running;
  byId("combine-open").classList.toggle("hidden", !combine.output);
  byId("combine-add-other").disabled = running;
}

/** Go to the previous (-1) or next (+1) visible settings group. */
function moveSection(delta) {
  collectVisibleForm(false);
  const groups = visibleGroups();
  const index = groups.findIndex(group => group.id === ModelUI.active);
  if (groups[index + delta]) switchPage(groups[index + delta].id);
}

/** Buttons of the Combine geometries page. */
function bindCombine() {
  listen("combine-add-other", "click", () => send("CombineAdd", {}));
  listen("combine-open", "click", () => send("CombineOpen", {}));
  listen("combine-reference", "change", event => send("CombineReference", { allow: event.target.checked }));
  const settings = () => ({
    stepDays: byId("combine-step").value.replace(",", "."),
    components: byId("combine-components").value,
    maxNorthAmplification: byId("combine-north").value.replace(",", ".")
  });
  listen("combine-run", "click", () => send("CombineRun", settings()));
  for (const id of ["combine-step","combine-components","combine-north"]) {
    listen(id,"change",() => {
      ModelUI.combineSettingsError = "";
      byId("combine-run").disabled = true;
      send("CombineSettings",settings());
    });
  }
  const help = {
    "combine-step": ["Epoch spacing", "Interval between common prediction epochs, in days. Increase for a coarser series. At least two epochs must fit inside the shared period.", "12 days"],
    "combine-components": ["Components", "2D estimates east and up with north set to zero. North leakage shows how actual north motion would appear in those components. 3D needs at least three independent look vectors. A left-looking track or a different heading can provide north sensitivity.", "Automatic"],
    "combine-north": ["Maximum north noise amplification", "Ratio of north-component noise to unit LOS noise. Near-polar tracks may poorly constrain north. In Automatic, values above this threshold switch the solution to east and up. Lower it to require stronger north sensitivity.", "6 (ratio)"],
    "combine-reference": ["Different reference areas", "Each track measures motion relative to its own reference area. Enable this only if you accept their relative motion entering the combined components.", "Disabled"]
  };
  Object.entries(help).forEach(([id,[label,what,defaults]]) => {
    byId(id + "-help").appendChild(PhaseParamHelp.button(id,label,{what,defaults}));
  });
}

/** Send event NAME with DATA to MATLAB. */
function send(name, data) {
  if (ModelUI.bridge) ModelUI.bridge.sendEventToMATLAB(name, data || {});
}

/** Add an event listener to element ID, if it exists. */
function listen(id, eventName, callback) {
  const node = byId(id);
  if (node) node.addEventListener(eventName, callback);
}
/** document.getElementById shorthand. */
function byId(id) { return document.getElementById(id); }
/** VALUE as an array (MATLAB sends single structs unwrapped). */
function asArray(value) { if (!value) return []; return Array.isArray(value) ? value : [value]; }
/** Finite [lon, lat] rows from MATLAB JSON (N x 2, nested, or 2 x N). */
function matrix(value) {
  if (!Array.isArray(value)) return [];
  let rows = value;
  if (rows.length >= 6 && rows.length % 2 === 0 && rows.every(Number.isFinite)) {
    rows = Array.from({length: rows.length/2}, (_, i) => rows.slice(2*i, 2*i+2));
  }
  while (rows.length === 1 && Array.isArray(rows[0]) && Array.isArray(rows[0][0])) rows = rows[0];
  if (rows.length === 2 && rows[0]?.length > 2 && rows[0].length === rows[1]?.length) {
    rows = rows[0].map((lon,index) => [lon,rows[1][index]]);
  }
  return rows.filter(row => Array.isArray(row) && row.length >= 2)
    .map(row => [Number(row[0]),Number(row[1])])
    .filter(row => Number.isFinite(row[0]) && Number.isFinite(row[1]));
}
/**
 * Polygon from MATLAB JSON, closed on its first vertex.
 * Note: this global replaces the homonymous helper of map.js, loaded earlier.
 */
function closePolygon(value) {
  const points = matrix(value).map(point => [...point]);
  if (!points.length) return [];
  const first = points[0], last = points[points.length-1];
  if (first[0] !== last[0] || first[1] !== last[1]) points.push([...first]);
  return points;
}
/** VALUE as text; null and undefined become "". */
function textValue(value) { return value === null || value === undefined ? "" : String(value); }
/** VALUE as text for a number input ("" when not numeric). */
function numberValue(value) { return value === null || value === undefined || Number.isNaN(Number(value)) ? "" : String(value); }
/** Date as the YYYY-MM-DD value of a date input. */
function dateInputValue(value) {
  const raw = textValue(value);
  if (/^\d{4}-\d{2}-\d{2}$/.test(raw)) return raw;
  const compact = raw.replace(/[^0-9]/g, "");
  return compact.length === 8 ? `${compact.slice(0,4)}-${compact.slice(4,6)}-${compact.slice(6,8)}` : "";
}
/**
 * VALUE as HTML-escaped text.
 * Note: this global replaces the homonymous helper of map.js, loaded earlier.
 */
function escapeHtml(value) {
  const node = document.createElement("div");
  node.textContent = textValue(value);
  return node.innerHTML;
}
/** VALUE escaped for an HTML attribute. */
function escapeAttribute(value) { return escapeHtml(value).replace(/`/g, "&#96;"); }

/** Show uncaught interface errors in the error banner. */
window.addEventListener("error", event => {
  const banner = byId("error-banner");
  if (!banner) return;
  banner.textContent = `Interface error: ${event.message}`;
  banner.classList.remove("hidden");
});

/**
 * Figures of the last successful run as a grid of cards; a card opens the
 * viewer, which steps through the figures with the arrow keys. MATLAB
 * copies the figures beside the page (phase_model.resultPreviews).
 */
function renderResults() {
  const results = asArray(ModelUI.state?.results);
  const section = byId("results");
  section.classList.toggle("hidden", !results.length || Boolean(ModelUI.state?.running));
  const key = results.map(item => item.url).join("|");
  if (ModelUI.resultsKey === key) return;
  ModelUI.resultsKey = key;
  byId("results-count").textContent = results.length === 1 ? "1 figure" : `${results.length} figures`;
  const grid = byId("results-grid");
  grid.replaceChildren();
  results.forEach((item, index) => {
    const card = document.createElement("li");
    const button = document.createElement("button");
    button.type = "button"; button.className = "result-card"; button.title = item.file;
    const frame = document.createElement("span"); frame.className = "result-thumb";
    const image = document.createElement("img"); image.src = item.url; image.alt = ""; image.loading = "lazy"; image.decoding = "async";
    frame.appendChild(image);
    const title = document.createElement("strong"); title.textContent = item.title;
    const file = document.createElement("span"); file.className = "result-file"; file.textContent = item.file;
    button.append(frame, title, file);
    button.addEventListener("click", () => openResultViewer(index));
    card.appendChild(button); grid.appendChild(card);
  });
}

function openResultViewer(index) {
  const results = asArray(ModelUI.state?.results);
  if (!results.length) return;
  ModelUI.resultIndex = (index + results.length) % results.length;
  const item = results[ModelUI.resultIndex];
  byId("result-viewer-title").textContent = item.title;
  byId("result-viewer-file").textContent = item.file;
  byId("result-viewer-position").textContent = `${ModelUI.resultIndex + 1} of ${results.length}`;
  const image = byId("result-viewer-image"); image.src = item.url; image.alt = item.title;
  byId("result-previous").disabled = byId("result-next").disabled = results.length < 2;
  const viewer = byId("result-viewer");
  if (!viewer.open) viewer.showModal();
}

/** Bind the results section and its viewer once. */
function setupResults() {
  listen("results-folder", "click", () => send("OpenResult", {}));
  listen("result-open", "click", () => send("OpenResult", { index: (ModelUI.resultIndex || 0) + 1 }));
  listen("result-close", "click", () => byId("result-viewer").close());
  listen("result-previous", "click", () => openResultViewer((ModelUI.resultIndex || 0) - 1));
  listen("result-next", "click", () => openResultViewer((ModelUI.resultIndex || 0) + 1));
  const viewer = byId("result-viewer");
  viewer.addEventListener("keydown", event => {
    if (event.key === "ArrowLeft") { event.preventDefault(); openResultViewer((ModelUI.resultIndex || 0) - 1); }
    if (event.key === "ArrowRight") { event.preventDefault(); openResultViewer((ModelUI.resultIndex || 0) + 1); }
  });
  viewer.addEventListener("click", event => { if (event.target === viewer) viewer.close(); });
}
