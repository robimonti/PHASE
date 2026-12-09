"use strict";

/**
 * PhaseMap that draws PS points and circles on a canvas.
 * Shared by the Reference area and Unwrapping check pages.
 *
 * Data:
 *   points  - rows [lon, lat, value, index] drawn with colourOf(row)
 *   circles - {lon, lat, radiusM, colour, width?, dash?, label?}
 *   extra   - optional rows [lon, lat, colour] drawn larger, on top
 */
class PhasePointMap extends PhaseMap {
  /**
   * OPTIONS: onPick(lon, lat) on a click that is not a pan;
   * colourOf(row) and describe(row) for the points; onTilesRequested.
   */
  constructor(container, options) {
    super(container, {...options, maxZoom:23});
    this.onPick = options.onPick || (() => {});
    this.colourOf = options.colourOf || (() => "#a7acb4");
    this.describe = options.describe || (() => "");
    this.canvas = document.createElement("canvas");
    Object.assign(this.canvas.style, {position:"absolute", inset:"0", zIndex:"2", pointerEvents:"none"});
    container.appendChild(this.canvas);
    this.points = []; this.circles = []; this.extra = []; this.hitPoints = [];
    container.addEventListener("pointermove", event => this.inspectPoint(event));
  }
  /** Fit POINTS ([lon, lat] rows) without animation. */
  fitBounds(points) { PhaseQualityMap.prototype.fitBounds.call(this, points); }
  /** A click that is not the end of a pan reports its position. */
  mapClick(event) {
    if (this.suppressClick) { this.suppressClick = false; return; }
    const geo = this.geoAtEvent(event);
    this.onPick(geo.lon, geo.lat);
  }
  /** Draw the base map, the points, the highlighted points and the circles. */
  render() {
    super.render();
    if (!this.canvas) return;
    const w=this.container.clientWidth, h=this.container.clientHeight, d=Math.min(window.devicePixelRatio||1,2);
    this.canvas.width=w*d; this.canvas.height=h*d; this.canvas.style.width=`${w}px`; this.canvas.style.height=`${h}px`;
    const ctx=this.canvas.getContext("2d"); ctx.scale(d,d); this.hitPoints=[];
    const visible=p=>p.x>=0 && p.x<=w && p.y>=0 && p.y<=h;
    for (const row of this.points) {
      const p=this.screenAtGeo(row[0],row[1]); if(!visible(p)) continue;
      ctx.fillStyle=this.colourOf(row);
      ctx.beginPath(); ctx.arc(p.x,p.y,2.6,0,Math.PI*2); ctx.fill();
      this.hitPoints.push({x:p.x,y:p.y,row});
    }
    for (const row of this.extra) {
      const p=this.screenAtGeo(row[0],row[1]); if(!visible(p)) continue;
      ctx.fillStyle=row[2]; ctx.strokeStyle="rgba(255,255,255,.9)"; ctx.lineWidth=1;
      ctx.beginPath(); ctx.arc(p.x,p.y,4,0,Math.PI*2); ctx.fill(); ctx.stroke();
    }
    for (const circle of this.circles) {
      const c=this.screenAtGeo(circle.lon,circle.lat);
      const metresPerWorld=2*Math.PI*6371000*Math.cos(circle.lat*Math.PI/180);
      const radius=Math.max(3, circle.radiusM/metresPerWorld*this.worldScale());
      ctx.lineWidth=circle.width||2; ctx.strokeStyle=circle.colour; ctx.setLineDash(circle.dash||[]);
      ctx.beginPath(); ctx.arc(c.x,c.y,radius,0,Math.PI*2); ctx.stroke(); ctx.setLineDash([]);
      if (circle.label) { ctx.fillStyle=circle.colour; ctx.font="600 12px system-ui, sans-serif"; ctx.fillText(circle.label, c.x+radius+4, c.y-4); }
    }
  }
  /** Describe the point under the pointer in the coordinate bar. */
  inspectPoint(event) {
    if (this.pan) return;
    const r=this.container.getBoundingClientRect(), x=event.clientX-r.left, y=event.clientY-r.top;
    let best=null, distance=64;
    for (const p of this.hitPoints) { const dd=(p.x-x)**2+(p.y-y)**2; if(dd<distance){best=p.row;distance=dd;} }
    if (best) this.updateCoordinate({lon:best[0],lat:best[1]}, this.describe(best));
  }
  /** Zoom to the [lon, lat] rows of ROWS. */
  fitRows(rows) { if (rows.length) this.fitBounds(rows.map(p=>[p[0],p[1]])); }
}

/** Rows of a MATLAB matrix sent as JSON (a single row arrives as a flat array). */
function matrixRows(value) {
  let rows=asArray(value);
  if (rows.length && !Array.isArray(rows[0])) rows=[rows];
  return rows;
}

/** Fill the export SELECT with NAMES, keeping the current choice when possible. */
function fillExportSelect(select, names) {
  const current=select.value;
  select.replaceChildren(...names.map(name=>{ const o=document.createElement("option"); o.value=name; o.textContent=name; return o; }));
  if (names.includes(current)) select.value=current;
}
