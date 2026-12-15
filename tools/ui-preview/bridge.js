"use strict";
/*
 * Stand-in for the MATLAB uihtml component, injected by serve.py.
 *
 * The page receives the fixture state through htmlComponent.Data, exactly
 * as phase_<module>.App sends it, then setup(htmlComponent) is called.
 * Events the page sends to MATLAB are printed in the console and forwarded
 * to the preview shell, so a UI change can be checked for unchanged events.
 *
 * Query parameters of the page URL:
 *   scenario  idle | dirty | running | error | done   (modules)
 *             empty | project                         (hub home and nav)
 *   page      section id to open after start-up (e.g. run)
 *   view      nav | home                              (hub/index.html)
 *   active    active hub section                      (hub nav view)
 */
(() => {
  const script = document.currentScript;
  const module = script.dataset.module;
  const page = script.dataset.page;
  const params = new URLSearchParams(location.search);
  const scenario = params.get("scenario") || "idle";

  class PreviewComponent {
    constructor(data) { this.data = data; this.listeners = new Map(); }
    get Data() { return this.data; }
    /** A page writes Data to talk to MATLAB (hub pages). */
    set Data(value) { this.data = value; forward("Data", value); }
    addEventListener(name, listener) {
      if (!this.listeners.has(name)) this.listeners.set(name, []);
      this.listeners.get(name).push(listener);
    }
    sendEventToMATLAB(name, data) { forward(name, data); }
    /** What MATLAB does with sendEventToHTMLSource (or Data = for DataChanged). */
    receive(name, data) {
      if (name === "DataChanged") this.data = data;
      (this.listeners.get(name) || []).forEach(listener => listener({ Data: data }));
    }
  }

  function forward(name, data) {
    console.info(`[to MATLAB] ${module}/${page} ${name}`, data);
    if (window.parent !== window) {
      window.parent.postMessage({ source: "phase-preview", module, page, name, data }, "*");
    }
  }

  const PROJECT = {
    projectName: "Demo · Milano ASC 117", projectPath: "/Users/demo/PHASE_projects/Demo",
    inputCount: 48, datasetCount: 2, exportCount: 14,
  };

  async function initialData() {
    if (module === "hub") return hubData();
    const response = await fetch(`/__preview/fixtures/${module}.json`, { cache: "no-store" });
    return applyScenario(await response.json());
  }

  function hubData() {
    const project = scenario !== "empty";
    const progress = project
      ? { preprocessingComplete: true, stampsComplete: false, modelComplete: false, recommended: "stamps" }
      : { preprocessingComplete: false, stampsComplete: false, modelComplete: false, recommended: "preprocessing" };
    if (page === "stamps_dataset.html") {
      return { view: "datasets", names: ["ASC_117", "DSC_168"],
        paths: ["/Users/demo/PHASE_projects/Demo/StaMPS/ASC_117", "/Users/demo/PHASE_projects/Demo/StaMPS/DSC_168"],
        selected: "/Users/demo/PHASE_projects/Demo/StaMPS/ASC_117" };
    }
    if ((params.get("view") || "home") === "nav") {
      return { view: "nav", active: params.get("active") || "project", version: "v7.5.0",
        updateEnabled: true, ...progress };
    }
    return project
      ? { view: "home", ...PROJECT, ...progress }
      : { view: "home", projectName: "", projectPath: "", inputCount: "—", datasetCount: "—", exportCount: "—", ...progress };
  }

  const LOG = [
    "Preflight: StaMPS installation found",
    "Preflight: TRAIN disabled for this run",
    "Unsaved settings stored in input_StaMPS.mat",
  ].map((message, index) => ({ time: `10:4${index}:0${index}`, message }));

  function applyScenario(state) {
    const s = { ...state };
    if (scenario === "dirty") s.dirty = true;
    if (scenario === "running") {
      Object.assign(s, { running: true, status: "running", statusDetail: "Processing" });
      if (module === "stamps") Object.assign(s, { liveLogUrl: "runtime_logs/stamps_run.txt", patchCount: 4 });
      if (module === "preprocessing") s.runProgress = { percentage: 46, phase: "Interferogram formation · 11 of 24",
        elapsedSeconds: 2710, etaSeconds: 3180, startedAt: "", indeterminate: false };
      if (module === "model") s.progress = { percentage: 38, phase: "Spatial covariance estimation" };
      s.logs = LOG;
    }
    if (scenario === "error") {
      Object.assign(s, { status: "error", statusDetail: "Processing stopped with an error" });
      s.logs = [...LOG, { time: "10:52:17", message: "Error using ps_unwrap (line 118): SNAPHU failed with exit status 1" }];
    }
    if (scenario === "done") {
      Object.assign(s, { status: "success", statusDetail: "Completed" });
      if (module === "stamps") s.pickerAvailable = true;
      s.logs = [...LOG, { time: "11:58:03", message: "Processing finished · exports published" }];
    }
    return s;
  }

  const domReady = new Promise(resolve => {
    if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", resolve, { once: true });
    else resolve();
  });

  Promise.all([initialData(), domReady]).then(([data]) => {
    const component = new PreviewComponent(data);
    window.phasePreview = component; // console: phasePreview.receive("PhaseLog", {time, message})
    if (typeof window.setup !== "function") { console.error("No setup(htmlComponent) on this page"); return; }
    window.setup(component);
    const target = params.get("page");
    if (target && typeof window.switchPage === "function") window.switchPage(target);
  }).catch(error => console.error("PHASE preview bridge:", error));
})();
