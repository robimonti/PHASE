"use strict";

/**
 * COSMO-SkyMed master selection panel: perpendicular baselines against
 * time, the expected-coherence ranking of master candidates and the weather
 * screening of the AOI. Data come from csk_master_selection.json, written by
 * cskBaselines.m and completed by the master selector or the preview.
 */

/** PhaseMap that shows weather cells instead of product footprints. */
class PhaseWeatherMap extends PhaseMap {
  /** Draw the weather cells, coloured by status (dry, wet, snow, unknown). */
  renderFootprints() {
    clearNode(this.layers.footprints);
    this.footprints.forEach(item => {
      const path = this.pathNode(closePolygon(item.coordinates), `map-footprint weather-cell ${item.status || "unknown"}`, true);
      path.setAttribute("tabindex", "0");
      path.setAttribute("aria-label", `${item.name}, ${item.source}`);
      path.addEventListener("pointerenter", event => this.showTooltip(item, event));
      path.addEventListener("pointermove", event => this.positionTooltip(event));
      path.addEventListener("pointerleave", () => this.hideTooltip());
      path.addEventListener("focus", event => this.showTooltip(item, event));
      path.addEventListener("blur", () => this.hideTooltip());
      this.layers.footprints.appendChild(path);
    });
  }

  /** Draw the AOI outline only (not editable here). */
  renderAoi() {
    clearNode(this.layers.aoi);
    clearNode(this.layers.vertices);
    if (this.polygon.length >= 4) this.layers.aoi.appendChild(this.pathNode(this.polygon, "map-aoi", true));
  }
}

/** Controller of the COSMO-SkyMed master selection panel. */
const CskMasterPanel = {
  map: null,
  focusDate: "",

  /** Create the weather map; ONTILESREQUESTED forwards tile requests to MATLAB. */
  init(onTilesRequested) {
    this.map = new PhaseWeatherMap(byId("csk-weather-map"), { onTilesRequested });
  },

  /** Parsed csk_master_selection.json from the app state, or null. */
  data() {
    const text = PhaseUI.state?.cskMaster;
    if (!text) return null;
    try { return JSON.parse(text); } catch { return null; }
  },

  /** Show or hide the panel and redraw chart, ranking, weather map and notes. */
  render() {
    const panel = byId("csk-master-panel");
    const visible = PhaseUI.active === "master" && constellationCode() === "CSK";
    panel.classList.toggle("hidden", !visible);
    if (!visible) return;
    const automatic = Boolean(PhaseUI.config.auto_master);
    const running = Boolean(PhaseUI.state?.running);
    const button = byId("csk-baselines-button");
    button.classList.toggle("hidden", automatic);
    button.disabled = running;
    byId("csk-master-description").textContent = automatic
      ? "PHASE ranks every acquisition by the expected coherence it would give as master and screens the best five for rain and snow. The result appears here once the master step has run."
      : "Rank the imported acquisitions by expected coherence as master and screen the best five, plus your date, for rain and snow. Click a date to use it as master.";

    const data = this.data();
    const ready = Boolean(data?.available && asArray(data.acquisitions).length >= 2);
    byId("csk-master-content").classList.toggle("hidden", !ready);
    byId("csk-master-empty").classList.toggle("hidden", ready);
    if (!ready) {
      byId("csk-master-empty").textContent = data?.message
        ? `Baselines unavailable: ${data.message}`
        : (automatic ? "No baselines yet: they are computed when preprocessing starts."
                     : "No baselines yet: press Show baselines.");
      return;
    }
    const acquisitions = asArray(data.acquisitions);
    const selection = data.selection || {};
    const manual = automatic ? "" : String(PhaseUI.config.master_date || "").replace(/[^0-9]/g, "");
    const known = new Set(acquisitions.map(item => item.date));
    const master = (manual && known.has(manual)) ? manual
      : (known.has(selection.master) ? selection.master : data.recommended);
    if (!known.has(this.focusDate)) this.focusDate = "";
    const missing = manual && !known.has(manual) ? manual : "";
    this.renderChart(data, acquisitions, master, !automatic);
    this.renderRanking(data, acquisitions, master, selection, !automatic, missing ? "Reference" : "Master");
    this.renderWeather(data, this.focusDate || master);
    byId("csk-selection-summary").textContent = missing
      ? `Manual master ${isoDate(missing)} is not among the imported acquisitions. Baselines are shown relative to ${isoDate(master)}; click a date to choose it.`
      : this.summary(data, selection, master, automatic);
    const model = data.model || {};
    byId("csk-model-note").textContent =
      `Expected coherence: mean over the stack of (1 − ΔT/5 yr)(1 − ΔB⊥/B⊥,c)` +
      `${model.dopplerUsed ? "(1 − Δf_DC/B_az)" : ""}, Hooper et al. (2007). ` +
      `Critical baseline B⊥,c = ${formatMetres(model.perpendicularCritical)} from wavelength, slant range, ` +
      `range bandwidth and incidence ${Number(model.incidence).toFixed(1)}° (Gatelli et al., 1994). ` +
      `Weather: Open-Meteo archive, precipitation in the 24 h before acquisition (ERA5, ~25 km) and snow depth (ERA5-Land, ~9 km).`;
  },

  /** One-line explanation of how the master was chosen. */
  summary(data, selection, master, automatic) {
    const rank = asArray(data.ranking).indexOf(master) + 1;
    const where = rank ? `rank ${rank} of ${asArray(data.ranking).length} by expected coherence` : "not ranked";
    if (automatic && selection.mode === "automatic") {
      const reason = { dry: "first dry candidate", "least affected": "no dry candidate, least rain and snow", unscreened: "weather unavailable" }[selection.reason] || "";
      return `Selected automatically: ${isoDate(master)} (${where}${reason ? `, ${reason}` : ""}).`;
    }
    if (!automatic) {
      const suggested = selection.suggested && selection.suggested !== master ? ` Suggested: ${isoDate(selection.suggested)}.` : "";
      return `Manual master ${isoDate(master)}: ${where}.${suggested}`;
    }
    return `Recommended by baselines: ${isoDate(data.recommended)}. Weather is screened when preprocessing starts.`;
  },

  /** Perpendicular baseline (relative to MASTER) against time, coloured by score. */
  renderChart(data, acquisitions, master, selectable) {
    const svg = byId("csk-baseline-chart");
    clearNode(svg);
    const width = Math.max(480, svg.clientWidth || svg.parentNode.clientWidth || 760), height = 290;
    svg.setAttribute("viewBox", `0 0 ${width} ${height}`);
    const pad = { left: 62, right: 18, top: 16, bottom: 34 };
    const reference = acquisitions.find(item => item.date === master) || acquisitions[0];
    const points = acquisitions.map(item => ({
      ...item, t: dateValue(item.date), baseline: Number(item.perpendicular) - Number(reference.perpendicular),
    }));
    const times = points.map(p => p.t), baselines = points.map(p => p.baseline).concat([0]);
    const span = Math.max(Math.max(...times) - Math.min(...times), 864e5);
    const x0 = Math.min(...times) - span * 0.04, x1 = Math.max(...times) + span * 0.04;
    const yRange = niceRange(Math.min(...baselines), Math.max(...baselines));
    const sx = t => pad.left + (t - x0) / (x1 - x0) * (width - pad.left - pad.right);
    const sy = b => height - pad.bottom - (b - yRange.min) / (yRange.max - yRange.min) * (height - pad.top - pad.bottom);

    yRange.ticks.forEach(value => {
      svg.appendChild(svgNode("line", { x1: pad.left, x2: width - pad.right, y1: sy(value), y2: sy(value), class: value === 0 ? "csk-axis-zero" : "csk-grid" }));
      const label = svgNode("text", { x: pad.left - 8, y: sy(value) + 3.5, class: "csk-tick", "text-anchor": "end" });
      label.textContent = `${Math.round(value)}`;
      svg.appendChild(label);
    });
    monthTicks(x0, x1).forEach(t => {
      svg.appendChild(svgNode("line", { x1: sx(t), x2: sx(t), y1: pad.top, y2: height - pad.bottom, class: "csk-grid" }));
      const label = svgNode("text", { x: sx(t), y: height - pad.bottom + 16, class: "csk-tick", "text-anchor": "middle" });
      label.textContent = new Date(t).toLocaleDateString("en-GB", { month: "short", year: "2-digit", timeZone: "UTC" });
      svg.appendChild(label);
    });
    const yTitle = svgNode("text", { x: 14, y: (pad.top + height - pad.bottom) / 2, class: "csk-axis-title", "text-anchor": "middle",
      transform: `rotate(-90 14 ${(pad.top + height - pad.bottom) / 2})` });
    yTitle.textContent = `B⊥ relative to ${isoDate(master)} [m]`;
    svg.appendChild(yTitle);

    const masterPoint = points.find(p => p.date === master);
    points.forEach(p => {
      if (p.date !== master) svg.appendChild(svgNode("line", { x1: sx(masterPoint.t), y1: sy(0), x2: sx(p.t), y2: sy(p.baseline), class: "csk-link" }));
    });
    const scores = points.map(p => Number(p.score));
    const low = Math.min(...scores), high = Math.max(...scores);
    points.forEach(p => {
      const isMaster = p.date === master;
      const node = svgNode("circle", { cx: sx(p.t), cy: sy(p.baseline), r: isMaster ? 8 : 5.5,
        class: `csk-point${isMaster ? " master" : ""}${selectable ? " selectable" : ""}`,
        fill: scoreColour((Number(p.score) - low) / Math.max(high - low, 1e-9)) });
      const title = svgNode("title");
      title.textContent = `${isoDate(p.date)} ${p.time || ""} UTC · B⊥ ${signed(p.baseline)} m · expected coherence as master ${Number(p.score).toFixed(2)}${p.mission ? ` · ${p.mission}` : ""}`;
      node.appendChild(title);
      if (selectable) node.addEventListener("click", () => this.chooseManual(p.date));
      svg.appendChild(node);
    });
  },

  /** Table of the five best candidates plus MASTER, with weather results. */
  renderRanking(data, acquisitions, master, selection, selectable, label = "Master") {
    const body = byId("csk-ranking-body");
    body.innerHTML = "";
    const ranking = asArray(data.ranking);
    const weather = new Map(asArray(selection.weather?.candidates).map(entry => [entry.date, entry]));
    const dates = [...new Set([...ranking.slice(0, 5), master].filter(Boolean))];
    const byDate = new Map(acquisitions.map(item => [item.date, item]));
    dates.forEach(date => {
      const item = byDate.get(date) || {};
      const spread = Math.max(...acquisitions.map(other => Math.abs(Number(other.perpendicular) - Number(item.perpendicular))));
      const entry = weather.get(date);
      const row = document.createElement("tr");
      row.className = `${date === master ? "csk-master-row" : ""}${date === this.focusDate ? " focused" : ""}`;
      row.innerHTML = `<td>${ranking.indexOf(date) + 1 || "—"}</td>` +
        `<td class="csk-date">${isoDate(date)}${date === master ? ` <span class="count-pill">${label}</span>` : ""}</td>` +
        `<td>${Number(item.score).toFixed(2)}</td><td>${formatMetres(spread)}</td>` +
        `<td><span class="weather-badge ${entry?.status || "none"}">${entry ? entry.status : "not screened"}</span></td>` +
        `<td>${entry && Number.isFinite(entry.meanPrecipitation24h) ? `${entry.meanPrecipitation24h.toFixed(1)} mm` : "—"}</td>` +
        `<td>${entry && Number.isFinite(entry.snowFraction) ? `${Math.round(100 * entry.snowFraction)}%` : "—"}</td>`;
      row.addEventListener("mouseenter", () => { this.renderWeather(data, date); });
      row.addEventListener("mouseleave", () => { this.renderWeather(data, this.focusDate || master); });
      row.addEventListener("click", () => {
        this.focusDate = date;
        if (selectable) this.chooseManual(date); else this.render();
      });
      body.appendChild(row);
    });
  },

  /** Show the weather cells screened for DATE on the map. */
  renderWeather(data, date) {
    const entry = asArray(data.selection?.weather?.candidates).find(candidate => candidate.date === date);
    const half = Number(data.selection?.weather?.cellDegrees || 0.1) / 2;
    const cells = asArray(entry?.cells).filter(cell => Number.isFinite(cell.lon) && Number.isFinite(cell.lat)).map((cell, index) => {
      const wet = Number(cell.precipitation24h) >= 0.1, snow = Number(cell.snowDepth) >= 0.01;
      const known = Number.isFinite(cell.precipitation24h);
      return {
        id: `weather-${index}`,
        name: `${isoDate(date)} · cell ${cell.lat.toFixed(2)}° N, ${cell.lon.toFixed(2)}° E`,
        source: `Rain 24 h: ${known ? `${cell.precipitation24h.toFixed(1)} mm` : "n/a"} · snow ${Number.isFinite(cell.snowDepth) ? `${Math.round(100 * cell.snowDepth)} cm` : "n/a"}`,
        status: !known ? "unknown" : (snow ? "snow" : (wet ? "wet" : "dry")),
        coordinates: [[cell.lon - half, cell.lat - half], [cell.lon + half, cell.lat - half],
                      [cell.lon + half, cell.lat + half], [cell.lon - half, cell.lat + half]],
      };
    });
    const [w, e, s, n] = asArray(data.bounds).map(Number);
    const aoi = [[w, s], [e, s], [e, n], [w, n], [w, s]];
    byId("csk-weather-caption").textContent = entry
      ? `Weather on ${isoDate(date)} ${entry.time || ""} UTC: ${entry.status}${entry.error ? ` (${entry.error})` : ""}`
      : `No weather screening for ${isoDate(date)}.`;
    const map = this.map;
    const firstFit = !map.initialised;
    map.setData({ coastlines: asArray(PhaseUI.state?.map?.coastlines), footprints: cells, polygon: aoi });
    if (firstFit && map.initialised) map.fitBounds(cells.length ? cells.flatMap(cell => cell.coordinates) : aoi, false);
  },

  /** Use DATE as manual master (only when automatic selection is off). */
  chooseManual(date) {
    const control = byId("field-master_date");
    if (!control || PhaseUI.config.auto_master) return;
    control.value = toIsoDate(date);
    control.dispatchEvent(new Event("change", { bubbles: true }));
    const selector = byId("available-master-dates");
    if (selector) selector.value = [...selector.options].some(option => option.value === control.value) ? control.value : "";
    this.render();
  },
};

/** YYYYMMDD as YYYY-MM-DD, or "—". */
function isoDate(date) { return toIsoDate(date) || "—"; }
/** Milliseconds since the epoch (UTC) of a YYYYMMDD date. */
function dateValue(date) { return Date.UTC(Number(date.slice(0, 4)), Number(date.slice(4, 6)) - 1, Number(date.slice(6, 8))); }
/** Rounded VALUE with an explicit "+" sign when positive. */
function signed(value) { const rounded = Math.round(value); return `${rounded > 0 ? "+" : ""}${rounded}`; }
/** VALUE as "1,234 m", or "—". */
function formatMetres(value) { return Number.isFinite(Number(value)) ? `${Math.round(Number(value)).toLocaleString("en-GB")} m` : "—"; }

/** Axis {min, max, ticks} with round steps covering [LOW, HIGH]. */
function niceRange(low, high) {
  if (high - low < 1) { low -= 50; high += 50; }
  const raw = (high - low) / 5, magnitude = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 2.5, 5, 10].map(f => f * magnitude).find(s => s >= raw);
  const min = Math.floor(low / step) * step, max = Math.ceil(high / step) * step;
  const ticks = [];
  for (let v = min; v <= max + step / 2; v += step) ticks.push(Math.abs(v) < step / 1e6 ? 0 : v);
  return { min, max, ticks };
}

/** First-of-month ticks between START and END (ms), at most about eight. */
function monthTicks(start, end) {
  const months = (end - start) / (30.44 * 864e5), every = [1, 2, 3, 6, 12].find(m => months / m <= 8) || 12;
  const ticks = [], date = new Date(start);
  let cursor = Date.UTC(date.getUTCFullYear(), date.getUTCMonth() + 1, 1);
  while (cursor <= end) {
    const d = new Date(cursor);
    if (d.getUTCMonth() % every === 0) ticks.push(cursor);
    cursor = Date.UTC(d.getUTCFullYear(), d.getUTCMonth() + 1, 1);
  }
  return ticks;
}

/**
 * Sequential scale from pale grey-blue (lowest expected coherence in the
 * stack) to PHASE blue (highest).
 */
function scoreColour(fraction) {
  const f = Math.min(1, Math.max(0, fraction));
  const from = [196, 205, 222], to = [53, 101, 207];
  return `rgb(${from.map((c, i) => Math.round(c + (to[i] - c) * f)).join(",")})`;
}
