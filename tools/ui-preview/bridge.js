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
 *   scenario  idle | dirty | running | error | done | stress   (modules)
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
    sendEventToMATLAB(name, data) {
      forward(name, data);
      if (module === "stamps" && name === "TsPicker") setTimeout(() => this.receive("TsPickerData", tsPickerReply(data)), 250);
      if (module === "stamps" && name === "CdsSetup") this.cdsSetup(data);
    }
    /** ERA5 setup as MATLAB runs it: packages (installed the first time), CDS check, save. */
    cdsSetup(request) {
      const later = (ms, fn) => setTimeout(fn, ms);
      if (request.action === "status") {
        later(300, () => this.receive("CdsSetupData", this.cdsSaved
          ? { ok: true, configured: true, source: "profile", message: "An API key is saved in your user profile. Test the connection to check it with CDS." }
          : { ok: true, configured: false, source: "none", message: "No API key yet. Paste your CDS API key, then verify and save it." }));
        return;
      }
      const progress = (stage, state, detail) => this.receive("CdsSetupProgress", { stage, state, detail });
      progress("packages", "running", "Checking the ERA5 Python packages");
      let t = 600;
      if (!this.cdsPackages) {
        ["Collecting cdsapi<0.8,>=0.7.7", "Collecting netCDF4<2,>=1.6", "Downloading netCDF4-1.7.2-cp311-cp311-macosx_11_0_arm64.whl (2.6 MB)",
         "Collecting scipy", "Downloading scipy-1.14.1-cp311-cp311-macosx_14_0_arm64.whl (23.1 MB)", "Installing collected packages: cftime, scipy, netCDF4, cdsapi",
         "Collecting pyaps3==0.3.7", "Successfully installed pyaps3-0.3.7"].forEach(line => { t += 700; later(t, () => progress("packages", "installing", line)); });
      }
      t += 500; later(t, () => { this.cdsPackages = true; progress("packages", "done", "ERA5 Python packages ready"); progress("verify", "running", "Checking the API key with CDS"); });
      t += 1500; later(t, () => {
        const bad = request.action === "save" && /fail/i.test(request.token || "");
        if (!bad && request.action === "save") this.cdsSaved = true;
        this.receive("CdsSetupData", bad
          ? { ok: false, stage: "verify", message: "CDS rejected the API key. Copy it again from your CDS profile page. Nothing was saved." }
          : { ok: true, configured: true, source: "profile", message: `CDS accepted the API key${request.action === "save" ? " and PHASE saved it in your user profile" : ""}. Remember to accept the ERA5 licence on the CDS website: this check does not download data.` });
      });
    }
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
    aoi: { polygon: [[9.6588, 45.1883], [9.7287, 45.0685], [9.9385, 45.1319], [9.8286, 45.1812]], zoom: 0, tiles: [] },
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
    const ago = days => new Date(Date.now() - days * 864e5).toISOString().slice(0, 19);
    const recent = [
      { name: "Venezia lagoon DSC 95", path: "/Users/demo/PHASE_projects/Venezia_DSC_095", opened: ago(1),
        aoi: { polygon: [[12.18, 45.25], [12.52, 45.25], [12.60, 45.52], [12.22, 45.55]], zoom: 0, tiles: [] } },
      { name: "Ancona landslide monitoring 2018–2024", path: "/Volumes/Data/InSAR/very/long/folder/structure/Ancona_landslide_ASC_015", opened: ago(4) },
      { name: "Test PHASE 7", path: "/Users/demo/Documents/Test_PHASE7", opened: ago(30) },
    ];
    if (scenario === "stress") recent.push(...recent.map((r, i) => ({ ...r, name: `${r.name} copy ${i + 1}`, opened: ago(60 + i) })));
    return project
      ? { view: "home", ...PROJECT, ...progress, recent }
      : { view: "home", projectName: "", projectPath: "", inputCount: "—", datasetCount: "—", exportCount: "—", ...progress,
          recent: [{ name: PROJECT.projectName, path: PROJECT.projectPath, opened: ago(0) }, ...recent] };
  }

  const LOG = [
    "Preflight: StaMPS installation found",
    "Preflight: TRAIN disabled for this run",
    "Unsaved settings stored in input_StaMPS.mat",
  ].map((message, index) => ({ time: `10:4${index}:0${index}`, message }));

  // "error" and "done" start as a run and change state after a moment,
  // as MATLAB does, so the run monitor shows the transition.
  const ENDS_RUN = ["error", "done"].includes(scenario);

  function applyScenario(state, phase = ENDS_RUN ? "running" : scenario) {
    const s = { ...state };
    if (module === "preprocessing") s.update = stackUpdate(phase);
    if (phase === "dirty") s.dirty = true;
    if (phase === "stress") return stressState(s);
    if (phase === "running") {
      Object.assign(s, { running: true, status: "running", statusDetail: "Processing" });
      if (module === "stamps") Object.assign(s, { liveLogUrl: "runtime_logs/stamps_run.txt", patchCount: 4 });
      if (module === "preprocessing") s.runProgress = { percentage: 46, phase: "Coregistration and interferograms · slave 11 of 24 · S1A_IW_SLC__1SDV_20210317",
        elapsedSeconds: 2710, etaSeconds: 2700, etaHighSeconds: 3900, startedAt: "2026-12-15T09:12:40", indeterminate: false };
      if (module === "model") s.progress = { percentage: 38, phase: "Spatial covariance estimation" };
      s.logs = LOG;
    }
    if (phase === "error") {
      Object.assign(s, { status: "error", statusDetail: "Processing stopped with an error" });
      if (module === "stamps") Object.assign(s, { liveLogUrl: "runtime_logs/stamps_run_error.txt", patchCount: 4 });
      s.logs = [...LOG, { time: "10:52:17", message: "Error using ps_unwrap (line 118): SNAPHU failed with exit status 1" }];
    }
    if (phase === "done") {
      Object.assign(s, { status: "success", statusDetail: "Completed" });
      if (module === "stamps") Object.assign(s, { liveLogUrl: "runtime_logs/stamps_run_done.txt", patchCount: 4 });
      if (module === "preprocessing") s.runProgress = { percentage: 100, phase: "Preprocessing completed",
        elapsedSeconds: 6120, etaSeconds: -1, startedAt: "", indeterminate: false };
      if (module === "model") Object.assign(s, { progress: { percentage: 100, phase: "Model completed", elapsedSeconds: 842 },
        results: modelFigures(), resultsDir: "/Users/demo/PHASE_projects/Demo/30_RESULTS/MODEL/run_20261216_115803" });
      if (module === "stamps") s.pickerAvailable = true;
      s.logs = [...LOG, { time: "11:58:03", message: "Processing finished · exports published" }];
    }
    return s;
  }

  // Processed Sentinel-1 stack as phase_preprocessing.stackStatus sends it:
  // idle has new images, dirty an unfinished run, error an interrupted update.
  function stackUpdate(phase) {
    if (phase === "stress") return { context: {}, results: [], status: "", busy: false,
      stack: { exists: false, canUpdate: false, blocker: "This track has no processed stack yet. Process its first images with Start preprocessing." } };
    const dates = Array.from({ length: 47 }, (_, i) => new Date(Date.UTC(2025, 2, 17 + 12 * i)).toISOString().slice(0, 10).replace(/-/g, ""));
    const scene = (sat, date) => `${sat}_IW_SLC__1SDV_${date}T171405_${date}T171433_009913_013C22_7B1D.zip`;
    const stack = { exists: true, canUpdate: phase !== "error", blocker: "", interrupted: phase === "error",
      finishStep: phase === "dirty" ? 6 : 0, finishReason: phase === "dirty" ? "3 date(s) have no LIA raster." : "",
      master: "20260910", dates, first: dates[0], last: dates[46], track: 15, pass: "ASCENDING", swaths: ["IW2"],
      aoi: [9.481, 45.292, 9.55, 45.329], dataset: "ASC_S1_Mar25_Sep26", nextDataset: "ASC_S1_Mar25_Oct26", nextDatasetExists: false,
      newDates: ["20261004", "20261016"], estimate: [620, 1010],
      settings: { polarisation: "VV", dem_name: "Copernicus 30m Global DEM", dem_file: "", dem_name_coreg: "Copernicus 30m Global DEM",
        dem_file_coreg: "", dem_resampling: "NEAREST_NEIGHBOUR", lon_min: 9.481, lat_min: 45.292, lon_max: 9.55, lat_max: 45.329,
        generate_lia: true, generate_coherence: false },
      images: [
        { name: scene("S1C", "20260910"), date: "20260910", sizeBytes: 4.4e9, status: "Already in the stack" },
        { name: scene("S1A", "20260927"), date: "20260927", sizeBytes: 4.1e9, status: "Different track (168 instead of 15)" },
        { name: scene("S1C", "20261004"), date: "20261004", sizeBytes: 4.5e9, status: "new" },
        { name: scene("S1C", "20261016"), date: "20261016", sizeBytes: 4.5e9, status: "new" },
      ] };
    if (phase === "error") stack.blocker = "The last update was interrupted while part of the stack was set aside. Restore the stack to continue.";
    return { busy: false, status: "Found 2 newer compatible image(s).", stack,
      context: { available: true, latestDate: dates[46], message: "" },
      results: ["20261028", "20261109"].map(date => ({ sceneName: scene("S1C", date).slice(0, -4), date, pathNumber: 15, frameNumber: 146,
        platform: "Sentinel-1C", polarization: "VV+VH" })) };
  }

  // Stand-ins for the PNG figures of a Model run: a coloured field with axes.
  function modelFigures() {
    const figure = (title, hueA, hueB, seed) => {
      let dots = "";
      for (let i = 0; i < 160; i += 1) {
        const x = 60 + ((i * 97 + seed * 31) % 520), y = 40 + ((i * 57 + seed * 13) % 300);
        const t = Math.sin(x / 90 + seed) * Math.cos(y / 70);
        dots += `<circle cx="${x}" cy="${y}" r="4" fill="hsl(${t < 0 ? hueA : hueB},70%,${92 - Math.abs(t) * 45}%)"/>`;
      }
      const svg = `<svg xmlns="http://www.w3.org/2000/svg" width="640" height="400" viewBox="0 0 640 400"><rect width="640" height="400" fill="#fff"/>` +
        `<rect x="50" y="30" width="540" height="320" fill="#f4f5f7" stroke="#999"/>${dots}` +
        `<text x="320" y="385" font-family="Helvetica" font-size="16" text-anchor="middle">${title}</text></svg>`;
      return `data:image/svg+xml;charset=utf-8,${encodeURIComponent(svg)}`;
    };
    return [
      ["PS in the area of interest", "AOI_PS.png", 214, 4],
      ["Area of interest in context", "AOI_context.png", 140, 30],
      ["Mean displacement (raw)", "AOI_meanDispl_RAW.png", 214, 4],
      ["Average velocity", "AOI_AvgVelocity.png", 214, 4],
      ["Uncertainty", "AOI_uncertainty.png", 40, 280],
      ["Displacement at P01", "ExtrDispl_P01.png", 214, 4],
    ].map(([title, file, a, b], i) => ({ title, file, url: figure(title, a, b, i + 1),
      path: `/Users/demo/PHASE_projects/Demo/30_RESULTS/MODEL/run_20261216_115803/figures/${file}` }));
  }

  // Worst-case data (see the break-ui checklist): very long paths and names,
  // a 4000-line log with unbroken tokens, many warnings, a long phase text.
  const LONG_PATH = "/Volumes/Archivio_Progetti_Esterni_2026/Monitoraggio_Frane_Valtellina_e_Valchiavenna/PHASE_projects/" +
    "Sentinel1_Descending_Track_168_Subswath_IW2_Burst_3-9_2017-2026_Reprocessing_v3/StaMPS/DSC_168_subarea_Chiesa_in_Valmalenco";
  function stressState(s) {
    const logs = [];
    for (let i = 0; i < 4000; i += 1) {
      const t = `${String(8 + Math.floor(i / 3600)).padStart(2, "0")}:${String(Math.floor(i / 60) % 60).padStart(2, "0")}:${String(i % 60).padStart(2, "0")}`;
      let message = `PS_SELECT : patch ${1 + (i % 120)} of 120 · ${(41276 + i * 13).toLocaleString("en-US")} candidates evaluated`;
      if (i % 250 === 0) message = `Warning: coherence below 0.25 in ${12 + (i % 7)} interferograms of PATCH_${1 + (i % 120)}`;
      if (i % 997 === 0) message = `Reading ${LONG_PATH}/PATCH_${1 + (i % 120)}/pscands.1.ij_with_a_very_long_unbroken_file_name_${"x".repeat(80)}.mat`;
      logs.push({ time: t, message });
    }
    return {
      ...s, running: true, status: "running", statusDetail: "Processing", logs, liveLogUrl: "",
      workDir: LONG_PATH, rootDir: LONG_PATH, patchCount: 120,
      runProgress: { percentage: 63.4, phase: "Coregistration and interferograms · slave 187 of 312 · S1B_IW_SLC__1SDV_20210317T053012_20210317T053039_026045_031BE2_4F1A",
        elapsedSeconds: 98765, etaSeconds: 52000, etaHighSeconds: 71000, startedAt: "2026-12-14T06:41:00", indeterminate: false },
      progress: { percentage: 63.4, phase: "Spatio-temporal stochastic covariance estimation for 1,248,902 persistent scatterers in 120 tiles", elapsedSeconds: 98765 },
    };
  }

  // Synthetic StaMPS series for the TS Points page: 6,000 PS near Milan,
  // 120 dates over five years, a subsiding patch and seasonal noise.
  const TS = (() => {
    let seed = 7; const rand = () => (seed = (seed * 16807) % 2147483647) / 2147483647;
    const days = Array.from({ length: 120 }, (_, i) => Math.round(i * 15.2));
    const ps = Array.from({ length: 6000 }, () => {
      const lon = 9.12 + rand() * 0.16, lat = 45.42 + rand() * 0.1;
      const bowl = Math.exp(-(((lon - 9.21) / 0.03) ** 2 + ((lat - 45.47) / 0.02) ** 2));
      return { lon, lat, rate: -12 * bowl + (rand() - 0.5) * 2, amp: rand() * 3 };
    });
    return { days, ps };
  })();
  function tsPickerReply(request) {
    const reply = { action: request.action, ok: true, message: "" };
    if (request.action === "load") {
      Object.assign(reply, { points: TS.ps.map((p, i) => [p.lon, p.lat, p.rate, i + 1]), pointCount: TS.ps.length,
        rateLimit: 9.4, valueType: "v-dao", firstDate: "2019-01-04", lastDate: "2023-12-21", dateCount: TS.days.length,
        list: [{ id: "P01", lon: 9.2102, lat: 45.4698, radiusM: 100 }], message: `${TS.ps.length} PS loaded (v-dao). Previous point list loaded.` });
    } else if (request.action === "snap") {
      let best = 0, bestD = Infinity;
      TS.ps.forEach((p, i) => { const d = ((p.lon - request.lon) * 78000) ** 2 + ((p.lat - request.lat) * 111320) ** 2; if (d < bestD) { bestD = d; best = i; } });
      const p = TS.ps[best];
      reply.point = { index: best + 1, lon: p.lon, lat: p.lat, rate: p.rate, distanceM: Math.sqrt(bestD) };
    } else if (request.action === "series") {
      // Mean of the PS within each radius, as ts_export_batch writes it.
      const value = (p, d) => p.rate * d / 365.25 + p.amp * Math.sin(2 * Math.PI * d / 365.25) + Math.sin(d * 7.3 + p.amp) * 0.8;
      Object.assign(reply, { firstDate: "2019-01-04", days: TS.days, revision: request.revision,
        series: request.points.map(q => {
          const near = TS.ps.filter(p => ((p.lon - q.lon) * 78000) ** 2 + ((p.lat - q.lat) * 111320) ** 2 <= q.radiusM ** 2);
          const at = d => near.map(p => value(p, d));
          return { id: q.id, count: near.length,
            values: near.length ? TS.days.map(d => at(d).reduce((a, b) => a + b, 0) / near.length) : [],
            low: near.length ? TS.days.map(d => Math.min(...at(d))) : [],
            high: near.length ? TS.days.map(d => Math.max(...at(d))) : [],
            rate: near.length ? near.reduce((a, p) => a + p.rate, 0) / near.length : null };
        }) });
    } else if (request.action === "export") {
      reply.message = `${request.points.length} time series exported to project results.`;
    } else if (request.action === "save") {
      reply.message = "Point list saved.";
    } else {
      reply.cancelled = true;
    }
    return reply;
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
    if (ENDS_RUN && module !== "hub") {
      window.setTimeout(async () => {
        const response = await fetch(`/__preview/fixtures/${module}.json`, { cache: "no-store" });
        component.receive("DataChanged", applyScenario(await response.json(), scenario));
      }, 2500);
    }
  }).catch(error => console.error("PHASE preview bridge:", error));
})();
