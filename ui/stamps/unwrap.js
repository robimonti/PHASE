"use strict";

/** Colour and description of each status returned by phase_stamps.detectUnwrapJumps. */
const unwrapStatus = {
  correct:      {colour:"#2fbf71", text:"Wrong epoch — corrected by default"},
  confirm:      {colour:"#f29936", text:"Step with an abrupt edge — correct only if you confirm it"},
  undetermined: {colour:"#e0c341", text:"Step whose edge cannot be tested (noisy surroundings) — correct only if you confirm it"},
  deformation:  {colour:"#9b6bd6", text:"Step that fades out — likely real movement, not corrected"},
};

/** Unwrapping check page: detect jumps, inspect the groups, write a corrected export. */
class PhaseUnwrapView {
  /** Bind the page controls; SENDEVENT(name, payload) talks to MATLAB. */
  constructor(sendEvent) {
    this.send=sendEvent; this.el=id=>document.getElementById(id);
    this.busy=false; this.running=false; this.available=false; this.workDir="";
    this.loaded=false; this.loadTried=false; this.groups=[]; this.detected=false; this.halfWavelength=NaN; this.timeOrigin="";
    this.map=new PhasePointMap(this.el("unwrap-map"), {
      onTilesRequested:requests=>this.send("MapTilesRequested",{requests}),
      colourOf:()=>"rgba(167,172,180,.75)",
      describe:row=>`PS ${row[3]}`,
    });
    this.el("unwrap-detect").onclick=()=>this.request("UnwrapDetect",this.options());
    this.el("unwrap-fit").onclick=()=>this.map.fitRows(this.map.points);
    this.el("unwrap-create").onclick=()=>this.request("UnwrapCreate",{...this.options(), groups:this.selected(), detectionToken:this.detectionToken});
    this.el("unwrap-source").onchange=()=>{ this.clear(); this.load(); };
    ["unwrap-radius","unwrap-min"].forEach(id=>this.el(id).addEventListener("input",()=>this.invalidateDetection()));
    this.controls();
  }
  /** Follow the app state; a new folder or a run clears the page. */
  setState(state) {
    const running=Boolean(state.running);
    if (this.workDir && (this.workDir!==state.workDir || (running && !this.running))) this.clear();
    this.running=running; this.workDir=state.workDir; this.available=Boolean(state.pickerAvailable);
    fillExportSelect(this.el("unwrap-source"), asArray(state.seriesExports)); this.controls();
    if (this.el("unwrap-page").classList.contains("active")) this.autoLoad();
  }
  /** Render when the page is shown; the first time, load the PS to frame the study area. */
  show() { this.map.render(); this.autoLoad(); }
  /** Load the PS once per export: a failed load is not retried on every state update. */
  autoLoad() { if (!this.loaded && !this.loadTried) this.load(); }
  /** Ask MATLAB for the PS of the chosen export (no detection yet). */
  load() {
    if (!this.available || this.busy || this.running) return;
    this.loadTried=true;
    this.request("UnwrapLoad",{source:this.el("unwrap-source").value});
  }
  /** Forget the loaded PS and the last detection (new export or new run). */
  clear() {
    this.detectionToken="";
    this.loaded=false; this.loadTried=false; this.groups=[]; this.detected=false; this.map.points=[]; this.map.extra=[]; this.map.circles=[]; this.map.render();
    this.el("unwrap-groups").replaceChildren(); this.message(""); this.controls();
  }
  /** Parameter changes invalidate the displayed group IDs before any export. */
  invalidateDetection() {
    this.detected=false;this.detectionToken="";this.groups=[];
    this.el("unwrap-groups").replaceChildren();this.map.extra=[];this.map.circles=[];this.map.render();
    this.message("Detection settings changed. Check the export again.");this.controls();
  }
  /** Detection options of the form, with the chosen export. */
  options() {
    return {source:this.el("unwrap-source").value, clusterRadiusM:Number(this.el("unwrap-radius").value),
      minClusterPoints:Number(this.el("unwrap-min").value)};
  }
  /** Ids of the ticked groups. */
  selected() { return [...this.el("unwrap-groups").querySelectorAll("input:checked")].map(box=>Number(box.value)); }
  /** Send NAME with PAYLOAD unless an operation is running. */
  request(name, payload) {
    if (this.busy || this.running) return;
    this.busy=true; this.controls(); this.send(name, payload);
    this.message({UnwrapLoad:"Loading the displacement export…",
      UnwrapDetect:"Checking every PS for jumps of whole half wavelengths…"}[name] || "Writing the corrected export…");
  }
  /** Enable the buttons that make sense now. */
  controls() {
    const idle=!this.busy && !this.running;
    this.el("unwrap-detect").disabled=!idle || !this.available;
    this.el("unwrap-source").disabled=!idle || !this.available;
    ["unwrap-radius","unwrap-min"].forEach(id=>this.el(id).disabled=!idle);
    this.el("unwrap-create").disabled=!idle || !this.detected || this.selected().length===0;
    this.el("unwrap-unavailable").classList.toggle("hidden", Boolean(this.available));
  }
  message(text, warning=false) {
    const node=this.el("unwrap-message"); node.textContent=text; node.classList.toggle("warning", warning);
  }
  /** Handle the UnwrapData event sent by MATLAB. */
  receive(data) {
    this.busy=false;
    if (!data?.ok) { this.message(data?.message || "Operation failed.", true); this.controls(); return; }
    if (data.action==="load") {
      this.loaded=true; this.map.points=matrixRows(data.points); this.map.fitRows(this.map.points);
    }
    if (data.action==="detect") {
      this.detectionToken=data.detectionToken;
      this.loaded=true;
      this.detected=true; this.groups=asArray(data.groups);
      this.halfWavelength=Number(data.halfWavelengthMm); this.timeOrigin=data.timeOrigin||"";
      this.map.points=matrixRows(data.points);
      this.map.extra=this.groups.flatMap(g=>matrixRows(g.points).map(p=>[p[0],p[1],unwrapStatus[g.status].colour]));
      this.map.circles=this.groups.map(g=>({lon:g.centerLonLat[0], lat:g.centerLonLat[1], radiusM:g.radiusM,
        colour:unwrapStatus[g.status].colour, width:2, label:`#${g.id}`}));
      this.renderGroups(); this.map.fitRows(this.map.points);
    }
    if(data.action==="create")this.invalidateDetection();
    this.message(data.message||""); this.controls();
  }
  /** Date of TIMEDAYS (days from the export origin), or "day N" when the origin is unknown. */
  date(timeDays) {
    if (!this.timeOrigin) return `day ${Math.round(timeDays)}`;
    const date=new Date(`${this.timeOrigin}T00:00:00Z`); date.setUTCDate(date.getUTCDate()+Math.round(timeDays));
    return date.toISOString().slice(0,10);
  }
  /** One row per group: tick box (not for likely movements), description, zoom on click. */
  renderGroups() {
    const node=this.el("unwrap-groups"); node.replaceChildren();
    if (!this.groups.length) { node.textContent="No group of unwrapping jumps found."; return; }
    for (const g of this.groups) {
      const row=document.createElement("div"); row.className="unwrap-group";
      const box=document.createElement("input"); box.type="checkbox"; box.value=g.id;
      box.checked=g.status==="correct"; box.disabled=g.status==="deformation"; box.onchange=()=>this.controls();
      const what=g.type==="epoch" ? `wrong epoch ${this.date(g.timeDays)}` : `step from ${this.date(g.timeDays)}`;
      const shift=`${g.cycles>0?"+":""}${g.cycles} cycle${Math.abs(g.cycles)===1?"":"s"} (${(g.cycles*this.halfWavelength).toFixed(1)} mm)`;
      const label=document.createElement("button"); label.type="button"; label.className="unwrap-group-label";
      label.innerHTML=`<i style="background:${unwrapStatus[g.status].colour}"></i><strong>#${g.id}</strong> ${what} · ${shift} · ${g.pointCount} PS<span>${unwrapStatus[g.status].text}</span>`;
      label.onclick=()=>this.map.fitRows(matrixRows(g.points));
      row.append(box,label); node.appendChild(row);
    }
  }
}
