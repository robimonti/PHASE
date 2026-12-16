"use strict";

/**
 * Atmospheric correction panel of the PSI hub (shown under the
 * "Atmospheric correction" settings group).
 *
 * - ERA5 access: guided CDS API key setup (CdsSetup <-> CdsSetupProgress,
 *   CdsSetupData). The key field is cleared as soon as the key is sent; the
 *   stages (packages, CDS check, save) show what is happening, with time.
 * - Areas: drawing of the linear estimation area and of the independent
 *   evaluation area (config fields atmosphere_estimation_polygon and
 *   atmosphere_validation_polygon), saved with the configuration.
 * - Controlled comparison: map, PS series and per-acquisition metrics of the
 *   last TRAIN run (AtmosphereLoad / AtmosphereCompare / AtmosphereExport
 *   <-> AtmosphereData, see phase_stamps.App.atmosphereOperation).
 */
class PhaseAtmosphereView {
  /** Bind the panel controls; SENDEVENT(name, payload) talks to MATLAB. */
  constructor(sendEvent) {
    this.send = sendEvent;
    this.el = id => document.getElementById(`atmosphere-${id}`);
    this.busy = false;        // a request is waiting for AtmosphereData
    this.running = false;     // processing or a comparison is running in MATLAB
    this.loaded = false;      // the page received data for this folder
    this.available = false;   // a TRAIN run with saved series exists
    this.point = 1;           // selected PS (index in the report)
    this.limit = 1;           // colour limit of the map [mm]
    this.workDir = "";
    this.coverage = [];       // footprints of the processed area
    this.cdsBusy = false;     // a CDS check is running
    this.cdsChecked = false;  // the CDS status was asked once

    this.map = new PhasePointMap(this.el("map"), {
      onTilesRequested: requests => this.send("MapTilesRequested", {requests}),
      colourOf: row => velocityColour(row[2], this.limit),
      describe: row => `PS ${row[3]} · ${Number(row[2]).toFixed(2)} mm`,
      onPick: (lon, lat) => this.pick(lon, lat),
      onPolygonChanged: polygon => {
        PhaseUI.config[this.areaField()] = polygon;
        markDirty();
        this.drawAreas();
      },
      onDrawingChanged: drawing => {
        this.el("draw").classList.toggle("hidden", drawing);
        this.el("finish").classList.toggle("hidden", !drawing);
        this.controls();
      },
    });
    // While drawing, a click adds a vertex (base map behaviour); otherwise
    // it picks a PS. Clicks on a vertex handle are left to the drag code.
    const pickClick = this.map.mapClick.bind(this.map);
    this.map.mapClick = event => {
      if (event.target.closest?.(".map-vertex")) return;
      if (this.map.drawing) PhaseMap.prototype.mapClick.call(this.map, event);
      else pickClick(event);
    };

    // ERA5 access. The links open in the system browser through MATLAB.
    this.el("era5-help").querySelectorAll("a").forEach((link, i) => link.addEventListener("click", event => {
      event.preventDefault();
      this.send("CdsOpenLink", {page: i === 0 ? "profile" : "licence"});
    }));
    this.el("cds-save").onclick = () => this.cdsRequest("save");
    this.el("cds-test").onclick = () => this.cdsRequest("test");
    this.el("cds-token").addEventListener("keydown", event => { if (event.key === "Enter") this.cdsRequest("save"); });
    this.el("cds-reveal").onclick = () => {
      const field = this.el("cds-token"), show = field.type === "password";
      field.type = show ? "text" : "password";
      this.el("cds-reveal").textContent = show ? "Hide" : "Show";
      this.el("cds-reveal").setAttribute("aria-pressed", String(show));
      this.el("cds-reveal").setAttribute("aria-label", show ? "Hide the API key" : "Show the API key");
    };
    this.cdsTimer = null;     // ticks the elapsed time of the active stage

    // Areas.
    this.el("role").onchange = () => { this.map.cancelDrawing(); this.drawAreas(); };
    this.el("draw").onclick = () => this.map.startDrawing();
    this.el("finish").onclick = () => this.map.finishDrawing();
    this.el("clear").onclick = () => {
      this.map.cancelDrawing();
      PhaseUI.config[this.areaField()] = [];
      markDirty();
      this.drawAreas();
    };
    this.el("load").onclick = () => this.request("AtmosphereLoad");
    this.el("fit").onclick = () => this.fit();

    // Comparison.
    this.el("compare").onclick = () => {
      this.message("Building an independent correction-off branch. Steps 6–8 can take as long as a normal " +
        "unwrapping run; progress appears in Run monitor.");
      this.request("AtmosphereCompare");
    };
    this.el("export").onclick = () => this.request("AtmosphereExport");
    this.el("epoch").onchange = () => this.request("AtmosphereLoad");
    this.el("layer").onchange = () => this.request("AtmosphereLoad");
  }

  /** Save or test the CDS API key (ACTION 'save', 'test' or 'status'). */
  cdsRequest(action) {
    // Reading the status is always allowed; checks wait for other work.
    if (this.cdsBusy || (action !== "status" && (this.busy || this.running))) return;
    const field = this.el("cds-token");
    const key = field.value.trim();
    if (action === "save" && !key) {
      this.cdsCallout("warning", "Paste your API key first", "Copy it from your CDS profile page (step 1).");
      field.focus();
      return;
    }
    field.value = "";
    field.type = "password"; this.el("cds-reveal").textContent = "Show";
    this.cdsBusy = true;
    this.controls();
    if (action === "status") {
      this.cdsCallout("", "Checking the configuration…", "");
    } else {
      this.cdsStages(action);
      this.cdsCallout("", action === "save" ? "Setting up ERA5 access…" : "Testing the connection…",
        "Keep this page open. The first time, installing the Python packages can take a few minutes.");
    }
    this.send("CdsSetup", action === "save" ? {action, token: key} : {action});
  }

  /** Reset the stage list for ACTION: the save stage only when saving. */
  cdsStages(action) {
    const list = this.el("cds-progress");
    list.classList.remove("hidden");
    list.querySelectorAll("[data-cds-stage]").forEach(item => {
      const skipped = item.dataset.cdsStage === "save" && action !== "save";
      item.className = `run-stage ${skipped ? "skipped" : "pending"}`;
      item.querySelector("[data-cds-detail]").textContent = skipped ? "Not needed for a connection test" : "";
      item.querySelector("[data-cds-time]").textContent = "";
      item.dataset.started = "";
    });
    this.cdsStage("packages", "running", "Checking PyAPS, CDS API, NetCDF4 and SciPy");
  }

  /** Mark STAGE as STATE ('running', 'installing', 'done' or 'failed'). */
  cdsStage(stage, state, detail) {
    const item = this.el("cds-progress").querySelector(`[data-cds-stage="${stage}"]`);
    if (!item) return;
    const active = state === "running" || state === "installing";
    item.className = `run-stage ${active ? "active" : state === "done" ? "done" : state === "failed" ? "failed" : "pending"}`;
    if (detail !== undefined) item.querySelector("[data-cds-detail]").textContent = detail;
    if (active && !item.dataset.started) item.dataset.started = String(Date.now());
    if (!active && item.dataset.started) {
      item.querySelector("[data-cds-time]").textContent = elapsedText(Date.now() - Number(item.dataset.started));
    }
    clearInterval(this.cdsTimer);
    if (active) {
      const tick = () => { item.querySelector("[data-cds-time]").textContent = elapsedText(Date.now() - Number(item.dataset.started)); };
      tick(); this.cdsTimer = setInterval(tick, 1000);
    }
  }

  /** Progress sent by MATLAB while it installs packages or asks CDS. */
  cdsProgress(data) {
    if (!data) return;
    if (this.el("cds-progress").classList.contains("hidden")) this.cdsStages("save");
    if (data.stage === "packages") {
      const detail = data.state === "installing" ? `Installing (first time only): ${data.detail}`
        : data.state === "done" ? "Installed and verified" : data.detail;
      this.cdsStage("packages", data.state, detail);
      if (data.state === "installing") this.cdsCallout("", "Installing the ERA5 Python packages…",
        "First time only. This usually takes one to three minutes; the full pip output is in the MATLAB command window.");
    } else if (data.stage === "verify") {
      this.cdsStage("packages", "done", "Installed and verified");
      this.cdsStage("verify", data.state, data.detail);
      this.cdsCallout("", "Checking the API key with CDS…", "This needs an internet connection and takes a few seconds.");
    }
  }

  /** Show the answer of a CDS request: badge, stages and callout. */
  cdsReceive(data) {
    this.cdsBusy = false;
    this.cdsChecked = true;
    clearInterval(this.cdsTimer);
    this.el("cds-token").value = "";
    const ok = Boolean(data?.ok), configured = Boolean(data?.configured);
    const source = data?.source || "";
    const badge = this.el("cds-badge");
    const progress = this.el("cds-progress");
    const asked = !progress.classList.contains("hidden");
    if (asked) {
      if (ok) {
        this.cdsStage("packages", "done", "Installed and verified");
        this.cdsStage("verify", "done", "CDS accepted the key");
        const save = progress.querySelector('[data-cds-stage="save"]');
        if (!save.classList.contains("skipped")) this.cdsStage("save", "done", "Stored in ~/.phase, readable only by you");
      } else {
        const failed = data?.stage === "packages" ? "packages" : "verify";
        this.cdsStage(failed, "failed", failed === "packages" ? "Installation failed" : "Not accepted");
        const save = progress.querySelector('[data-cds-stage="save"]');
        if (!save.classList.contains("skipped")) {
          save.className = "run-stage skipped";
          save.querySelector("[data-cds-detail]").textContent = "Nothing was saved";
        }
      }
    }
    if (ok && configured) {
      badge.dataset.state = "ready"; badge.textContent = source === "cdsapirc" ? "Ready · existing CDS setup" : "Ready";
      this.cdsCallout(asked ? "success" : "", asked ? "ERA5 access is ready" : (source === "cdsapirc" ? "Existing CDS setup found" : "API key saved"),
        data?.message || "");
    } else if (ok) {
      badge.dataset.state = "missing"; badge.textContent = "Not set up";
      this.cdsCallout("", "No API key yet", "Paste your CDS API key above, then choose Verify and save.");
    } else {
      badge.dataset.state = configured ? "ready" : "error"; badge.textContent = configured ? "Saved · check failed" : "Not set up";
      this.cdsCallout("danger", data?.stage === "packages" ? "Python packages not installed" : "The API key was not accepted",
        data?.message || "ERA5 setup unavailable.");
    }
    this.controls();
  }

  /** Status callout: KIND '', 'success', 'warning' or 'danger'. */
  cdsCallout(kind, title, text) {
    const node = this.el("cds-status");
    node.className = `run-callout era5-callout${kind ? ` ${kind}` : ""}`;
    node.replaceChildren();
    const heading = document.createElement("strong"); heading.textContent = title;
    node.appendChild(heading);
    if (text) { const body = document.createElement("span"); body.textContent = text; node.appendChild(body); }
  }

  /** Configuration field of the area being edited. */
  areaField() { return `atmosphere_${this.el("role").value}_polygon`; }

  /** Follow the app state; a new folder or a run clears the results. */
  setState(state) {
    if (this.workDir !== state.workDir || state.running) {
      this.loaded = false;
      this.available = false;
      this.map.points = [];
    }
    this.workDir = state.workDir;
    this.running = Boolean(state.running || state.atmosphereBusy);
    this.controls();
  }

  /** Called when the panel becomes visible. */
  show() {
    const era5 = PhaseUI.config.tropo_method === "a_era5";
    this.el("era5-help").classList.toggle("hidden", !era5);
    if (era5 && !this.cdsChecked && !this.cdsBusy) this.cdsRequest("status");
    this.drawAreas();
    this.map.render();
    if (!this.loaded && !this.busy && !this.running) this.request("AtmosphereLoad");
  }

  /** Draw the edited area as polygon and the other one as outline. */
  drawAreas() {
    this.map.setPolygon(PhaseUI.config[this.areaField()] || [], false);
    const role = this.el("role").value;
    const other = role === "estimation" ? "validation" : "estimation";
    const ring = matrixRows(PhaseUI.config[`atmosphere_${other}_polygon`] || []);
    this.map.footprints = this.coverage || [];
    if (ring.length) {
      this.map.footprints = [...this.map.footprints, {name: `${other} area`, coordinates: ring, selected: false}];
    }
    this.el("area-note").textContent = role === "estimation"
      ? "Linear estimation area: known stable PS with a useful height range. Empty means the entire AOI. " +
        "ERA5 and GACOS do not fit SAR phase in this area."
      : "Independent evaluation area: known stable PS excluded from linear estimation. Empty means insufficient " +
        "evidence. Completed comparisons use the areas saved with that run.";
    this.map.render();
  }

  /** Zoom to the PS, or to the processed area before a run. */
  fit() {
    if (this.map.points.length) this.map.fitRows(this.map.points);
    else this.map.fitToFootprints();
  }

  /** Select the PS nearest to a click (within 12 px) and show its series. */
  pick(lon, lat) {
    if (!this.available || this.busy) return;
    const target = this.map.screenAtGeo(lon, lat);
    let best = null;
    let distance = 144;
    for (const row of this.map.points) {
      const p = this.map.screenAtGeo(row[0], row[1]);
      const d = (p.x - target.x) ** 2 + (p.y - target.y) ** 2;
      if (d < distance) { distance = d; best = row; }
    }
    if (best) { this.point = best[3]; this.request("AtmosphereLoad"); }
  }

  /** Send NAME with the visible configuration and the view selection. */
  request(name) {
    if (this.busy || this.running) return;
    this.busy = true;
    this.controls();
    collectVisibleForm();
    this.send(name, {...payload(), layer: this.el("layer").value,
      epoch: Number(this.el("epoch").value) || 1, point: this.point});
  }

  /** Enable the controls that make sense now. */
  controls() {
    const idle = !this.busy && !this.running && !this.cdsBusy;
    for (const name of ["cds-token", "cds-save", "cds-test", "cds-reveal"]) this.el(name).disabled = !idle;
    const configured = this.el("cds-badge").dataset.state === "ready";
    this.el("cds-test").classList.toggle("hidden", !configured);
    this.el("cds-save").textContent = configured ? "Verify and replace" : "Verify and save";
    for (const name of ["draw", "finish", "clear", "load", "role"]) this.el(name).disabled = !idle;
    for (const name of ["compare", "export", "epoch", "layer"]) {
      this.el(name).disabled = !idle || !this.available || this.map.drawing;
    }
    for (const id of ["start-button", "save-button", "load-button"]) document.getElementById(id).disabled = !idle;
  }

  message(text) { this.el("message").textContent = text; }

  /** Show the data sent by MATLAB (see phase_stamps.atmosphereView). */
  receive(data) {
    this.busy = false;
    if (!data?.ok) {
      this.message(data?.message || "Atmospheric assessment unavailable.");
      this.controls();
      return;
    }
    const first = !this.loaded;
    this.loaded = true;
    this.available = Boolean(data.available);
    this.el("results").classList.toggle("hidden", !this.available);
    if (data.footprints) {
      // Before a run: the processed area and its PS, to draw the areas.
      this.coverage = asArray(data.footprints);
      this.map.setData(data);
      this.drawAreas();
    }
    if (this.available) this.showResults(data);
    else this.message(data.message || "Complete a TRAIN run to assess its correction.");
    this.drawAreas();
    if (first) this.fit();
    this.controls();
  }

  /** Map layer, acquisition list, PS series and metrics table. */
  showResults(data) {
    this.limit = Number(data.limit) || 1;
    this.map.points = matrixRows(data.points);
    this.point = data.point;

    const current = this.el("epoch").value;
    this.el("epoch").replaceChildren(...asArray(data.dates).map((date, i) => {
      const option = document.createElement("option");
      option.value = i + 1;
      option.textContent = date;
      return option;
    }));
    this.el("epoch").value = data.epoch || current || 1;

    this.message([`Saved run: ${data.method || "TRAIN"}`, data.status, data.comparisonKind,
      ...asArray(data.warnings), data.message || ""].filter(Boolean).join(" · "));
    this.el("legend").textContent = `Blue −${this.limit.toFixed(1)} → white 0 → red +${this.limit.toFixed(1)} mm. ` +
      "Map points may be thinned for display; all PS enter the assessment.";
    this.el("series").replaceChildren(atmosphereChart(asArray(data.timeDays),
      [data.before, data.after, data.removed], ["Before", "After", "Removed (export)"]));
    this.el("point").textContent = `PS ${data.point} (${data.lonlat.map(v => Number(v).toFixed(6)).join(", ")}) · ` +
      `velocity change ${formatAtmosphere(data.velocityChange)} mm/year · ` +
      `annual-amplitude change ${formatAtmosphere(data.annualAmplitudeChange)} mm. ` +
      "These changes are not automatic error flags.";

    // Metrics columns as in phase_stamps.assessAtmosphere: 2-5 dispersion and
    // correlation, 8-9 slope with height (1-based; 6-7 are in the export).
    this.el("metrics").replaceChildren(...matrixRows(data.metrics).map((row, i) => {
      const tr = document.createElement("tr");
      const cells = [data.dates[i], asArray(data.counts)[i], ...row.slice(1, 5).map(formatAtmosphere),
        ...row.slice(7, 9).map(formatAtmosphere)];
      cells.forEach(value => {
        const td = document.createElement("td");
        td.textContent = value;
        tr.appendChild(td);
      });
      return tr;
    }));
  }
}

/** Number with two decimals, or a dash when missing. */
function formatAtmosphere(value) {
  return value !== null && Number.isFinite(Number(value)) ? Number(value).toFixed(2) : "—";
}

/**
 * SVG chart of the before / after / removed series of one PS on common axes
 * (no fitted trend or rescaling). TIMES are days from the first acquisition;
 * missing values break the lines.
 */
function atmosphereChart(times, series, labels) {
  const svg = svgNode("svg", {viewBox: "0 0 900 230", class: "atmosphere-chart", role: "img",
    "aria-label": "LOS displacement time series"});
  const values = series.flat(Infinity).filter(v => v !== null && Number.isFinite(v)).map(Number);
  if (times.length < 2 || !values.length) return svg;
  const x0 = Number(times[0]);
  const x1 = Number(times[times.length - 1]);
  const lo = Math.min(0, ...values);
  const hi = Math.max(0, ...values);
  const px = t => 55 + 800 * (Number(t) - x0) / Math.max(x1 - x0, 1e-9);
  const py = v => 185 - 145 * (Number(v) - lo) / Math.max(hi - lo, 1e-9);

  // Zero line and time ticks.
  svg.appendChild(svgNode("line", {x1: 55, x2: 855, y1: py(0), y2: py(0), stroke: "#dce4ef", "stroke-width": 1}));
  for (const time of [x0, (x0 + x1) / 2, x1]) {
    const tick = svgNode("text", {x: px(time), y: 203, "text-anchor": "middle", fill: "#64748b"});
    tick.textContent = String(Math.round(time - x0));
    svg.appendChild(tick);
  }

  // One polyline per continuous run of finite values, and the legend.
  const colors = ["#64748b", "#3565cf", "#e12b83"];
  series.forEach((ys, j) => {
    let segment = [];
    const flush = () => {
      if (segment.length) {
        svg.appendChild(svgNode("polyline", {points: segment.join(" "), fill: "none", stroke: colors[j], "stroke-width": 2}));
      }
      segment = [];
    };
    asArray(ys).forEach((v, i) => {
      if (v !== null && Number.isFinite(v)) segment.push(`${px(times[i])},${py(v)}`);
      else flush();
    });
    flush();
    const label = svgNode("text", {x: 55 + j * 235, y: 20, fill: colors[j]});
    label.textContent = labels[j];
    svg.appendChild(label);
  });

  // Axis labels.
  for (const [text, x, y] of [[`${lo.toFixed(1)} mm`, 2, 185], [`${hi.toFixed(1)} mm`, 2, 45],
    ["Days from first acquisition", 320, 220]]) {
    const t = svgNode("text", {x, y});
    t.textContent = text;
    svg.appendChild(t);
  }
  return svg;
}

/** Elapsed time as "4 s" or "1 min 12 s". */
function elapsedText(ms) {
  const seconds = Math.max(0, Math.round(ms / 1000));
  return seconds < 60 ? `${seconds} s` : `${Math.floor(seconds / 60)} min ${String(seconds % 60).padStart(2, "0")} s`;
}
