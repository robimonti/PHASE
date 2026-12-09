"use strict";

/** PhaseMap that draws PS velocities and reference circles on a canvas. */
class PhaseReferenceMap extends PhaseMap {
  /** OPTIONS.onPick(lon, lat) is called when the map is clicked. */
  constructor(container, options) {
    super(container, {...options, maxZoom:23});
    this.onPick = options.onPick || (() => {});
    this.canvas = document.createElement("canvas");
    Object.assign(this.canvas.style, {position:"absolute", inset:"0", zIndex:"2", pointerEvents:"none"});
    container.appendChild(this.canvas);
    this.points = []; this.limit = 1; this.circles = []; this.hitPoints = [];
    container.addEventListener("pointermove", event => this.inspectPoint(event));
  }
  /** Fit POINTS without animation. */
  fitBounds(points) { PhaseQualityMap.prototype.fitBounds.call(this, points); }
  /** A click that is not the end of a pan picks the reference centre. */
  mapClick(event) {
    if (this.suppressClick) { this.suppressClick = false; return; }
    const geo = this.geoAtEvent(event);
    this.onPick(geo.lon, geo.lat);
  }
  /** Draw the base map, the PS coloured by velocity and the circles. */
  render() {
    super.render();
    if (!this.canvas) return;
    const w=this.container.clientWidth, h=this.container.clientHeight, d=Math.min(window.devicePixelRatio||1,2);
    this.canvas.width=w*d; this.canvas.height=h*d; this.canvas.style.width=`${w}px`; this.canvas.style.height=`${h}px`;
    const ctx=this.canvas.getContext("2d"); ctx.scale(d,d); this.hitPoints=[];
    for (const row of this.points) {
      const p=this.screenAtGeo(row[0],row[1]); if(p.x<0||p.x>w||p.y<0||p.y>h) continue;
      ctx.fillStyle=velocityColour(row[2], this.limit);
      ctx.beginPath(); ctx.arc(p.x,p.y,2.6,0,Math.PI*2); ctx.fill();
      this.hitPoints.push({x:p.x,y:p.y,row});
    }
    for (const circle of this.circles) {
      const c=this.screenAtGeo(circle.lon,circle.lat);
      const metresPerWorld=2*Math.PI*6371000*Math.cos(circle.lat*Math.PI/180);
      const radius=Math.max(3, circle.radiusM/metresPerWorld*this.worldScale());
      ctx.lineWidth=circle.width||2; ctx.strokeStyle=circle.colour; ctx.setLineDash(circle.dash||[]);
      ctx.beginPath(); ctx.arc(c.x,c.y,radius,0,Math.PI*2); ctx.stroke();
      ctx.setLineDash([]); ctx.fillStyle=circle.colour;
      ctx.beginPath(); ctx.arc(c.x,c.y,3,0,Math.PI*2); ctx.fill();
      if (circle.label) { ctx.font="600 12px system-ui, sans-serif"; ctx.fillText(circle.label, c.x+radius+4, c.y-4); }
    }
  }
  /** Show the velocity of the PS under the pointer. */
  inspectPoint(event) {
    if (this.pan) return;
    const r=this.container.getBoundingClientRect(), x=event.clientX-r.left, y=event.clientY-r.top;
    let best=null, distance=64;
    for (const p of this.hitPoints) { const dd=(p.x-x)**2+(p.y-y)**2; if(dd<distance){best=p.row;distance=dd;} }
    if (best) this.updateCoordinate({lon:best[0],lat:best[1]}, `velocity ${Number(best[2]).toFixed(2)} mm/year · click to centre the reference here`);
  }
}

/** Diverging colour of VALUE in [-LIMIT, LIMIT]: blue (away), white, red (towards). */
function velocityColour(value, limit) {
  const t=Math.max(-1, Math.min(1, Number(value)/Math.max(limit, 1e-6)));
  const lightness=96-46*Math.abs(t);
  return t<0 ? `hsl(214,78%,${lightness}%)` : `hsl(4,78%,${lightness}%)`;
}

/** Re-reference page: map, area controls, suggested areas and export. */
class PhaseReferenceView {
  /** Bind the page controls; SENDEVENT(name, payload) talks to MATLAB. */
  constructor(sendEvent) {
    this.send=sendEvent; this.el=id=>document.getElementById(id);
    this.loaded=false; this.busy=false; this.running=false; this.workDir="";
    this.current=null; this.candidates=[]; this.timer=null;
    this.map=new PhaseReferenceMap(this.el("reference-map"), {
      onTilesRequested:requests=>this.send("MapTilesRequested",{requests}),
      onPick:(lon,lat)=>{ this.el("reference-lon").value=lon.toFixed(6); this.el("reference-lat").value=lat.toFixed(6); this.changed(); },
    });
    this.el("reference-load").onclick=()=>this.load();
    this.el("reference-fit").onclick=()=>this.fit();
    this.el("reference-suggest").onclick=()=>this.request("ReferenceCandidates",{radiusM:this.radius()});
    this.el("reference-create").onclick=()=>{ if(this.valid()) this.request("ReferenceCreate",this.area()); };
    ["reference-lon","reference-lat","reference-radius"].forEach(id=>this.el(id).addEventListener("input",()=>this.changed()));
    this.el("reference-exclude").onchange=()=>this.changed();
    this.controls();
  }
  /** Follow the app state; a new folder or a run clears the page. */
  setState(state) {
    const running=Boolean(state.running);
    if (this.workDir && (this.workDir!==state.workDir || (running && !this.running))) {
      this.loaded=false; this.map.points=[]; this.candidates=[]; this.map.circles=[]; this.map.render();
      this.el("reference-candidates").replaceChildren(); this.el("reference-summary").replaceChildren();
    }
    this.running=running; this.workDir=state.workDir; this.available=Boolean(state.pickerAvailable); this.controls();
  }
  /** Load the export the first time the page is shown. */
  show() { this.map.render(); if(!this.loaded && !this.busy && !this.running && this.available) this.load(); }
  /** Ask MATLAB for the PS of the current export. */
  load() { this.request("ReferenceLoad",{}); this.message("Loading the displacement export…"); }
  /** Zoom to the loaded PS. */
  fit() { if(this.map.points.length) this.map.fitBounds(this.map.points.map(p=>[p[0],p[1]])); }
  /** Send NAME with PAYLOAD unless an operation is running. */
  request(name, payload) {
    if (this.busy || this.running) return;
    this.busy=true; this.controls(); this.send(name, payload);
  }
  radius() { return Number(this.el("reference-radius").value); }
  /** The circular area of the form, with the outlier option. */
  area() {
    return {lon:Number(this.el("reference-lon").value), lat:Number(this.el("reference-lat").value),
      radiusM:this.radius(), excludeOutliers:this.el("reference-exclude").checked};
  }
  /** True when the form holds a usable circle. */
  valid() {
    const a=this.area();
    return [a.lon,a.lat,a.radiusM].every(Number.isFinite) && a.radiusM>0 && Math.abs(a.lat)<=90 && Math.abs(a.lon)<=180;
  }
  /** Redraw the circles and preview the new area after the input settles. */
  changed() {
    this.drawCircles(); this.controls();
    clearTimeout(this.timer);
    if (this.loaded && this.valid()) this.timer=setTimeout(()=>this.request("ReferencePreview",this.area()), 350);
  }
  /** Enable the buttons that make sense now. */
  controls() {
    const idle=!this.busy && !this.running;
    this.el("reference-load").disabled=!idle || !this.available;
    this.el("reference-suggest").disabled=!idle || !this.loaded;
    this.el("reference-create").disabled=!idle || !this.loaded || !this.valid();
    this.el("reference-unavailable").classList.toggle("hidden", Boolean(this.available));
  }
  message(text, warning=false) {
    const node=this.el("reference-message"); node.textContent=text; node.classList.toggle("warning", warning);
  }
  /** Current StaMPS reference (grey), candidates (orange) and new area (green). */
  drawCircles() {
    const circles=[];
    const c=this.current;
    if (c && c.radiusM>0 && !(c.centerLonLat[0]===0 && c.centerLonLat[1]===0))
      circles.push({lon:c.centerLonLat[0], lat:c.centerLonLat[1], radiusM:c.radiusM, colour:"#c9ced6", dash:[6,4], label:"StaMPS reference"});
    this.candidates.forEach((k,i)=>circles.push({lon:k.centerLonLat[0], lat:k.centerLonLat[1], radiusM:k.radiusM, colour:"#f29936", width:1.5, label:`${i+1}`}));
    if (this.valid()) { const a=this.area(); circles.push({lon:a.lon, lat:a.lat, radiusM:a.radiusM, colour:"#2fbf71", width:2.5, label:"New reference"}); }
    this.map.circles=circles; this.map.render();
  }
  /** Handle the ReferenceData event sent by MATLAB. */
  receive(data) {
    this.busy=false;
    if (!data?.ok) { this.message(data?.message || "Operation failed.", true); this.controls(); return; }
    if (data.action==="load") {
      let points=asArray(data.points); if (points.length && !Array.isArray(points[0])) points=[points];
      this.loaded=true; this.map.points=points;
      this.map.limit=Number(data.velocityLimit)||1; this.current=data.current;
      this.el("reference-legend").textContent=`Velocity: blue −${this.map.limit.toFixed(1)} → white 0 → red +${this.map.limit.toFixed(1)} mm/year (current reference). Click the map to centre the new reference.`;
      this.fit(); this.drawCircles();
    }
    if (data.action==="candidates") { this.candidates=asArray(data.candidates); this.renderCandidates(data.sensitivity); this.drawCircles(); }
    if (data.preview) this.renderSummary(data.preview);
    this.message(data.message || (data.action==="preview" ? "Preview of the new reference (nothing written yet)." : ""));
    this.controls();
  }
  /** List the suggested areas; clicking one fills the form. */
  renderCandidates(sensitivity) {
    const node=this.el("reference-candidates"); node.replaceChildren();
    this.candidates.forEach((k,i)=>{
      const button=document.createElement("button"); button.type="button"; button.className="reference-candidate";
      button.textContent=`${i+1}. ${k.pointCount} PS · dispersion ${Number(k.velocityDispersion).toFixed(2)} mm/yr · mean ${Number(k.meanVelocity).toFixed(2)} mm/yr`;
      button.onclick=()=>{ this.el("reference-lon").value=Number(k.centerLonLat[0]).toFixed(6); this.el("reference-lat").value=Number(k.centerLonLat[1]).toFixed(6); this.el("reference-radius").value=k.radiusM; this.changed(); };
      node.appendChild(button);
    });
    if (sensitivity && Number.isFinite(sensitivity.velocitySpread)) {
      const note=document.createElement("p"); note.className="reference-note";
      note.textContent=`Choosing among these areas changes every velocity by up to ${sensitivity.velocitySpread.toFixed(2)} mm/year and every displacement by up to ${sensitivity.seriesSpread.toFixed(1)} mm: this is the uncertainty due to the reference.`;
      node.appendChild(note);
    }
  }
  /** Indicators of the chosen area and a sparkline of its mean series. */
  renderSummary(p) {
    const node=this.el("reference-summary"); node.replaceChildren();
    const rows=[["PS in the area", `${p.pointCount}${p.excludedCount?` (${p.excludedCount} excluded)`:""}`],
      ["Velocity dispersion", `${Number(p.velocityDispersion).toFixed(2)} mm/year`],
      ["Velocity shift", `${Number(p.velocityShift).toFixed(2)} mm/year subtracted from every PS`],
      ["Annual amplitude of the area", Number.isFinite(p.annualAmplitude)?`${Number(p.annualAmplitude).toFixed(1)} mm`:"series shorter than one year"]];
    for (const [label,value] of rows) { const item=document.createElement("div"); item.innerHTML=`<span>${label}</span><strong>${value}</strong>`; node.appendChild(item); }
    for (const text of asArray(p.warnings)) { const warn=document.createElement("p"); warn.className="reference-warning"; warn.textContent=text; node.appendChild(warn); }
    node.appendChild(sparkline(asArray(p.timeDays).map(Number), asArray(p.referenceSeries).map(Number)));
  }
}

/** SVG line of the mean displacement of the reference area (current reference). */
function sparkline(t, y) {
  const width=420, height=90, svg=svgNode("svg", {viewBox:`0 0 ${width} ${height}`, class:"reference-sparkline"});
  if (t.length<2) return svg;
  const t0=Math.min(...t), t1=Math.max(...t), y0=Math.min(0,...y), y1=Math.max(0,...y), dy=Math.max(y1-y0,1e-6);
  const px=v=>8+(v-t0)/Math.max(t1-t0,1e-6)*(width-16), py=v=>height-8-(v-y0)/dy*(height-16);
  svg.appendChild(svgNode("line", {x1:8, x2:width-8, y1:py(0), y2:py(0), class:"zero"}));
  svg.appendChild(svgNode("polyline", {points:t.map((v,i)=>`${px(v).toFixed(1)},${py(y[i]).toFixed(1)}`).join(" ")}));
  const title=svgNode("title"); title.textContent="Mean displacement of the new reference area in the current reference (mm)";
  svg.appendChild(title);
  return svg;
}
