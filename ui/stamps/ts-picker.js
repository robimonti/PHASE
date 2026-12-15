"use strict";

/**
 * TS Points page: map of the PS coloured by LOS rate, a list of points
 * (clicked on the map, typed or imported) with a search radius each, the
 * time series of the PS nearest to the last click, and the export of the
 * series around the listed points. MATLAB answers with TsPickerData.
 */
class PhaseTsPickerView {
  /** Bind the page controls; SENDEVENT(name, payload) talks to MATLAB. */
  constructor(sendEvent) {
    this.send=sendEvent; this.el=id=>document.getElementById(id);
    this.loaded=false; this.busy=false; this.running=false; this.available=false; this.workDir="";
    this.mode="snap"; this.points=[]; this.selected=-1; this.inspected=null; this.limit=1;
    this.map=new PhasePointMap(this.el("ts-map"), {
      onTilesRequested:requests=>this.send("MapTilesRequested",{requests}),
      onPick:(lon,lat)=>this.pick(lon,lat),
      colourOf:row=>velocityColour(row[2], this.limit),
      describe:row=>`LOS rate ${Number(row[2]).toFixed(2)} mm/yr · ${this.mode==="snap" ? "click to add this PS" : "click to place a point"}`,
    });
    document.querySelectorAll("[data-ts-mode]").forEach(button=>button.addEventListener("click",()=>this.setMode(button.dataset.tsMode)));
    this.el("ts-fit").onclick=()=>this.fit();
    this.el("ts-reload").onclick=()=>this.load();
    this.el("ts-import").onclick=()=>this.request("import");
    this.el("ts-save").onclick=()=>this.request("save",{points:this.payloadPoints()});
    this.el("ts-export").onclick=()=>this.request("export",{points:this.payloadPoints()});
    this.el("ts-add").onclick=()=>this.addTyped();
    this.el("ts-radius").addEventListener("change",()=>this.controls());
    this.setMode("snap");
    this.renderList(); this.renderChart(); this.controls();
  }

  /** Follow the app state; a new folder or a run clears the page. */
  setState(state) {
    const running=Boolean(state.running);
    if (this.workDir && (this.workDir!==state.workDir || (running && !this.running))) {
      this.loaded=false; this.map.points=[]; this.points=[]; this.selected=-1; this.inspected=null;
      this.renderList(); this.renderChart(); this.drawPoints();
    }
    this.running=running; this.workDir=state.workDir; this.available=Boolean(state.pickerAvailable);
    this.controls();
  }
  /** Load the series the first time the page is shown. */
  show() { this.map.render(); if (!this.loaded && !this.busy && !this.running && this.available) this.load(); }
  load() { this.message("Loading the persistent scatterers…"); this.request("load"); }
  fit() { this.map.fitRows(this.map.points); }
  /** Search radius for new points and the export [m]. */
  radius() { const value=Number(this.el("ts-radius").value); return Number.isFinite(value) && value>0 ? value : 100; }

  /** Send ACTION with PAYLOAD unless an operation is running. */
  request(action, payload={}) {
    if (this.busy || this.running) return;
    this.busy=true; this.controls();
    this.send("TsPicker", {...payload, action, defaultRadius:this.radius()});
  }

  setMode(mode) {
    this.mode=mode;
    document.querySelectorAll("[data-ts-mode]").forEach(button=>{
      const on=button.dataset.tsMode===mode;
      button.classList.toggle("selected", on); button.setAttribute("aria-pressed", String(on));
    });
    this.el("ts-hint").textContent = mode==="snap"
      ? "Click near a scatterer to add it · drag to pan · scroll to zoom"
      : "Click anywhere to place a point · drag to pan · scroll to zoom";
  }

  /** A click on the map: snap to the nearest PS (MATLAB) or place a free point. */
  pick(lon, lat) {
    if (!this.loaded) return;
    if (this.mode==="snap") { this.pendingAdd=true; this.request("snap",{lon,lat}); }
    else { this.addPoint(lon, lat); this.message("Free point added."); }
  }
  /** Add the point typed in the coordinate fields. */
  addTyped() {
    const lon=Number(this.el("ts-lon").value), lat=Number(this.el("ts-lat").value);
    if (!(Number.isFinite(lon) && Number.isFinite(lat) && Math.abs(lon)<=180 && Math.abs(lat)<=90)) {
      this.message("Type a longitude (−180…180) and a latitude (−90…90).", true); return;
    }
    this.addPoint(lon, lat); this.el("ts-lon").value=""; this.el("ts-lat").value="";
    this.message("Coordinates added to the selection.");
  }
  addPoint(lon, lat) {
    this.points.push({id:this.nextId(), lon, lat, radiusM:this.radius()});
    this.selected=this.points.length-1; this.renderList(); this.drawPoints(); this.controls();
  }
  /** Next free identifier P01, P02, … */
  nextId() {
    const ids=new Set(this.points.map(p=>String(p.id)));
    let n=1; while (ids.has(`P${String(n).padStart(2,"0")}`)) n+=1;
    return `P${String(n).padStart(2,"0")}`;
  }
  payloadPoints() { return this.points.map(p=>({id:String(p.id), lon:Number(p.lon), lat:Number(p.lat), radiusM:Number(p.radiusM)})); }
  /** True when every listed point can be exported. */
  valid() {
    return this.points.length>0 && this.points.every(p=>String(p.id).trim() && Number.isFinite(p.lon) && Number.isFinite(p.lat)
      && Math.abs(p.lon)<=180 && Math.abs(p.lat)<=90 && Number.isFinite(p.radiusM) && p.radiusM>0);
  }

  controls() {
    const idle=!this.busy && !this.running;
    const ready=idle && this.loaded;
    this.el("ts-unavailable").classList.toggle("hidden", this.available);
    this.el("ts-workspace").classList.toggle("hidden", !this.available);
    this.el("ts-reload").disabled=!idle || !this.available;
    this.el("ts-fit").disabled=!this.loaded;
    this.el("ts-import").disabled=!ready;
    this.el("ts-save").disabled=!ready || !this.points.length;
    this.el("ts-add").disabled=!ready;
    this.el("ts-export").disabled=!ready || !this.valid();
    this.el("ts-export").textContent = this.points.length>1 ? `Export ${this.points.length} points` : "Export selected point";
    this.el("ts-map").classList.toggle("busy", this.busy);
  }
  message(text, warning=false) {
    const node=this.el("ts-message"); node.textContent=text; node.classList.toggle("warning", warning);
  }

  /** Circles for the listed points (search radius) and the inspected PS. */
  drawPoints() {
    this.map.circles=this.points.map((p,i)=>({lon:p.lon, lat:p.lat, radiusM:p.radiusM,
      colour:i===this.selected ? "#ffffff" : "#ff4f8b", width:i===this.selected ? 3 : 2, label:String(p.id)}));
    this.map.extra=this.inspected ? [[this.inspected.lon, this.inspected.lat, "#ffffff"]] : [];
    this.map.render();
  }

  /** The editable list: ID, longitude, latitude, radius, remove. */
  renderList() {
    const list=this.el("ts-list"); list.replaceChildren();
    this.el("ts-count").textContent=String(this.points.length);
    if (!this.points.length) {
      const empty=document.createElement("li"); empty.className="ts-empty";
      empty.textContent="No points yet. Click the map, type coordinates or import a CSV.";
      list.appendChild(empty); return;
    }
    this.points.forEach((p,i)=>{
      const row=document.createElement("li"); row.className=`ts-row${i===this.selected ? " selected" : ""}`;
      row.addEventListener("click", event=>{ if (event.target.closest("input,button")) return; this.select(i); });
      const field=(key, width, step)=>{
        const input=document.createElement("input"); input.className="ts-cell"; input.style.width=width;
        input.type=key==="id" ? "text" : "number"; if (step) input.step=step;
        input.value=key==="id" ? p.id : (key==="radiusM" ? String(p.radiusM) : Number(p[key]).toFixed(6));
        input.setAttribute("aria-label", {id:"Point ID", lon:"Longitude", lat:"Latitude", radiusM:"Radius in metres"}[key]);
        input.addEventListener("focus", ()=>this.select(i, false));
        input.addEventListener("change", ()=>{
          p[key]=key==="id" ? input.value.trim() : Number(input.value);
          this.drawPoints(); this.controls();
        });
        return input;
      };
      const remove=document.createElement("button"); remove.type="button"; remove.className="ts-remove";
      remove.textContent="×"; remove.title=`Remove ${p.id}`; remove.setAttribute("aria-label", `Remove ${p.id}`);
      remove.addEventListener("click", ()=>{
        this.points.splice(i,1); this.selected=Math.min(this.selected, this.points.length-1);
        this.renderList(); this.drawPoints(); this.controls(); this.message("Point removed.");
      });
      row.append(field("id","100%"), field("lon","100%","0.000001"), field("lat","100%","0.000001"), field("radiusM","100%","10"), remove);
      list.appendChild(row);
    });
  }
  /** Highlight point I and show the series of the PS nearest to it. */
  select(i, rerender=true) {
    if (this.selected===i && !rerender) return;
    this.selected=i; if (rerender) this.renderList(); this.drawPoints();
    const p=this.points[i]; if (p && this.loaded) { this.pendingAdd=false; this.request("snap",{lon:p.lon, lat:p.lat}); }
  }

  /** Displacement of the inspected PS against time. */
  renderChart() {
    const meta=this.el("ts-chart-meta"), holder=this.el("ts-chart"); holder.replaceChildren();
    const s=this.inspected;
    if (!s) { meta.textContent="Click a scatterer to see its displacement."; holder.classList.add("empty"); return; }
    holder.classList.remove("empty");
    meta.textContent=`PS ${s.index.toLocaleString("en-US")} · ${Number(s.rate).toFixed(2)} mm/yr · ${Math.round(s.distanceM)} m from the click`;
    const days=asArray(s.days).map(Number), values=asArray(s.values).map(Number);
    const finite=values.filter(Number.isFinite);
    if (days.length<2 || !finite.length) return;
    const W=320, H=150, L=34, R=8, T=8, B=22;
    const t1=Math.max(...days), y0=Math.min(0,...finite), y1=Math.max(0,...finite), pad=Math.max((y1-y0)*.08, 1);
    const lo=y0-pad, hi=y1+pad;
    const x=v=>L+v/Math.max(t1,1e-6)*(W-L-R), y=v=>T+(hi-v)/(hi-lo)*(H-T-B);
    const svg=svgNode("svg",{viewBox:`0 0 ${W} ${H}`, class:"ts-chart-svg", role:"img", "aria-label":"Displacement of the selected PS"});
    [lo+pad, 0, hi-pad].filter((v,i,a)=>a.indexOf(v)===i).forEach(v=>{
      svg.appendChild(svgNode("line",{x1:L, x2:W-R, y1:y(v), y2:y(v), class:v===0 ? "zero" : "grid"}));
      const label=svgNode("text",{x:L-5, y:y(v)+3.5, class:"tick", "text-anchor":"end"}); label.textContent=v.toFixed(0); svg.appendChild(label);
    });
    const start=new Date(`${s.firstDate}T00:00:00Z`), end=new Date(start.getTime()+t1*864e5);
    [[L,"start",start],[W-R,"end",end]].forEach(([px,anchor,date])=>{
      const label=svgNode("text",{x:px, y:H-6, class:"tick", "text-anchor":anchor});
      label.textContent=date.toISOString().slice(0,10); svg.appendChild(label);
    });
    const path=days.map((d,i)=>Number.isFinite(values[i]) ? `${x(d).toFixed(1)},${y(values[i]).toFixed(1)}` : null).filter(Boolean);
    svg.appendChild(svgNode("polyline",{points:path.join(" "), class:"series"}));
    days.forEach((d,i)=>{ if (Number.isFinite(values[i])) svg.appendChild(svgNode("circle",{cx:x(d), cy:y(values[i]), r:1.8, class:"dot"})); });
    holder.appendChild(svg);
  }

  /** Handle the TsPickerData event sent by MATLAB. */
  receive(data) {
    this.busy=false;
    if (!data?.ok) { this.pendingAdd=false; this.message(data?.message || "Operation failed.", true); this.controls(); return; }
    if (data.action==="load") {
      this.loaded=true; this.map.points=matrixRows(data.points); this.limit=Number(data.rateLimit)||1;
      this.points=asArray(data.list).map(p=>({id:String(p.id), lon:Number(p.lon), lat:Number(p.lat), radiusM:Number(p.radiusM)}));
      this.selected=-1; this.inspected=null;
      this.el("ts-legend-min").textContent=`−${this.limit.toFixed(1)}`;
      this.el("ts-legend-max").textContent=`+${this.limit.toFixed(1)}`;
      this.el("ts-summary").textContent=`${Number(data.pointCount).toLocaleString("en-US")} PS · ${data.dateCount} dates · ${data.firstDate} → ${data.lastDate} · ${data.valueType}`;
      this.fit(); this.renderList(); this.renderChart(); this.drawPoints();
    }
    if (data.action==="snap" && data.point) {
      this.inspected={...data.point, ...data.series};
      if (this.pendingAdd) { this.addPoint(Number(data.point.lon), Number(data.point.lat)); data.message=`Added PS ${Number(data.point.index).toLocaleString("en-US")}.`; }
      this.pendingAdd=false; this.renderChart(); this.drawPoints();
    }
    if (data.action==="import" && !data.cancelled) {
      this.points=asArray(data.list).map(p=>({id:String(p.id), lon:Number(p.lon), lat:Number(p.lat), radiusM:Number(p.radiusM)}));
      this.selected=-1; this.renderList(); this.drawPoints();
      if (this.points.length) this.map.fitRows(this.points.map(p=>[p.lon,p.lat]));
    }
    if (data.message) this.message(data.message);
    this.controls();
  }
}
