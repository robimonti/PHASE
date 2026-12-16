"use strict";

/**
 * TS Points page: map of the PS coloured by LOS rate, a list of points
 * (clicked on the map, typed or imported) with a search radius each, the
 * series the export will write for those points, and the export itself.
 * MATLAB answers with TsPickerData.
 *
 * Chart: one point shows its series; several points show each series in
 * grey, their mean in pink and the highlighted point in blue. The series of
 * a point is the mean of the PS within its radius, exactly as
 * ts_export_batch writes it (phase_stamps.tsPointSeries); the shaded band
 * spans the smallest and largest PS of that radius at each date.
 */
class PhaseTsPickerView {
  /** Bind the page controls; SENDEVENT(name, payload) talks to MATLAB. */
  constructor(sendEvent) {
    this.send=sendEvent; this.el=id=>document.getElementById(id);
    this.loaded=false; this.busy=false; this.running=false; this.available=false; this.workDir="";
    this.mode="snap"; this.points=[]; this.selected=-1; this.limit=1;
    // Series of the list: requested after every change, matched by revision.
    this.revision=0; this.series=null; this.seriesTimer=null; this.seriesPending=false; this.requested=null;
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
      this.loaded=false; this.map.points=[]; this.points=[]; this.selected=-1; this.series=null; this.revision+=1;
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

  /** Send ACTION with PAYLOAD unless an operation is running; false if not sent. */
  request(action, payload={}) {
    if (this.busy || this.running) return false;
    this.busy=true; this.controls();
    this.send("TsPicker", {...payload, action, defaultRadius:this.radius()});
    return true;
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
    if (this.mode==="snap") this.request("snap",{lon,lat});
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
    this.selected=this.points.length-1; this.listChanged();
  }
  /** Redraw after the list changed and ask for its series. */
  listChanged() {
    this.revision+=1; this.renderList(); this.drawPoints(); this.renderChart(); this.controls();
    clearTimeout(this.seriesTimer);
    this.seriesTimer=setTimeout(()=>this.requestSeries(), 250);
  }
  /** Ask MATLAB for the series of the valid points (later if busy). */
  requestSeries() {
    const indices=this.points.map((p,i)=>this.pointValid(p) ? i : -1).filter(i=>i>=0);
    if (!this.loaded) return;
    if (!indices.length) { this.series={revision:this.revision, days:[], firstDate:"", items:[]}; this.renderChart(); this.renderList(); return; }
    const points=indices.map(i=>this.payloadPoint(this.points[i]));
    if (this.request("series",{points, revision:this.revision})) { this.requested={revision:this.revision, indices}; this.seriesPending=false; }
    else this.seriesPending=true;
  }
  /** Next free identifier P01, P02, … */
  nextId() {
    const ids=new Set(this.points.map(p=>String(p.id)));
    let n=1; while (ids.has(`P${String(n).padStart(2,"0")}`)) n+=1;
    return `P${String(n).padStart(2,"0")}`;
  }
  payloadPoint(p) { return {id:String(p.id), lon:Number(p.lon), lat:Number(p.lat), radiusM:Number(p.radiusM)}; }
  payloadPoints() { return this.points.map(p=>this.payloadPoint(p)); }
  pointValid(p) {
    return String(p.id).trim() && Number.isFinite(p.lon) && Number.isFinite(p.lat)
      && Math.abs(p.lon)<=180 && Math.abs(p.lat)<=90 && Number.isFinite(p.radiusM) && p.radiusM>0;
  }
  /** True when every listed point can be exported. */
  valid() { return this.points.length>0 && this.points.every(p=>this.pointValid(p)); }
  /** Series of point I from the last answer, if it matches the list. */
  seriesOf(i) { return this.series && this.series.revision===this.revision ? this.series.items[i] : undefined; }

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
  /** Status line; ACTION {label, run} adds a button such as Undo. */
  message(text, warning=false, action=null) {
    const node=this.el("ts-message"); node.textContent=text; node.classList.toggle("warning", warning);
    if (action) {
      const button=document.createElement("button"); button.type="button"; button.className="ts-message-action";
      button.textContent=action.label; button.addEventListener("click", ()=>action.run(), {once:true});
      node.append(" ", button);
    }
  }

  /** Circles for the listed points: their search radius, the highlighted one in white. */
  drawPoints() {
    this.map.circles=this.points.map((p,i)=>({lon:p.lon, lat:p.lat, radiusM:p.radiusM,
      colour:i===this.selected ? "#ffffff" : "#ff4f8b", width:i===this.selected ? 3 : 2, label:String(p.id)}));
    this.map.render();
  }

  /** The editable list: ID, longitude, latitude, radius, PS found, remove. */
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
      const field=(key, step)=>{
        const input=document.createElement("input"); input.className="ts-cell";
        input.type=key==="id" ? "text" : "number"; if (step) input.step=step;
        input.value=key==="id" ? p.id : (key==="radiusM" ? String(p.radiusM) : Number(p[key]).toFixed(6));
        input.setAttribute("aria-label", {id:"Point ID", lon:"Longitude", lat:"Latitude", radiusM:"Radius in metres"}[key]);
        input.addEventListener("focus", ()=>this.select(i, false));
        input.addEventListener("change", ()=>{ p[key]=key==="id" ? input.value.trim() : Number(input.value); this.listChanged(); });
        return input;
      };
      const found=document.createElement("span"); found.className="ts-found";
      const s=this.seriesOf(i);
      if (s) {
        found.textContent=String(s.count);
        found.classList.toggle("none", !s.count);
        found.title=s.count ? `${s.count} PS within ${p.radiusM} m: the export writes their mean`
          : "No PS within the radius: the export skips this point";
      } else { found.textContent="…"; found.title="Counting the PS within the radius"; }
      const rate=document.createElement("span"); rate.className="ts-rate";
      if (s && s.count && Number.isFinite(s.rate)) {
        rate.textContent=formatRate(s.rate); rate.classList.toggle("down", s.rate<=-0.05); rate.classList.toggle("up", s.rate>=0.05);
        rate.title=`Mean LOS rate of the ${s.count} PS within ${p.radiusM} m`;
      } else rate.textContent=s ? "—" : "";
      const remove=document.createElement("button"); remove.type="button"; remove.className="ts-remove";
      remove.textContent="×"; remove.title=`Remove ${p.id}`; remove.setAttribute("aria-label", `Remove ${p.id}`);
      remove.addEventListener("click", ()=>this.remove(i));
      row.append(field("id"), field("lon","0.000001"), field("lat","0.000001"), field("radiusM","10"), found, rate, remove);
      list.appendChild(row);
    });
  }
  /** Remove point I; the status line offers Undo until the next change. */
  remove(i) {
    const [point]=this.points.splice(i,1);
    if (this.selected>=this.points.length) this.selected=this.points.length-1;
    this.listChanged();
    const revision=this.revision;
    this.message(`${point.id} removed.`, false, {label:"Undo", run:()=>{
      if (this.revision!==revision) return;
      this.points.splice(Math.min(i, this.points.length), 0, point); this.selected=i;
      this.listChanged(); this.message(`${point.id} restored.`);
    }});
  }
  /** Highlight point I on the map and in the chart. */
  select(i, rerender=true) {
    if (this.selected===i && !rerender) return;
    this.selected=i; if (rerender) this.renderList(); this.drawPoints(); this.renderChart();
  }

  /** Series of the listed points: one in blue, or each in grey with their mean in pink. */
  renderChart() {
    const meta=this.el("ts-chart-meta"), holder=this.el("ts-chart"), legend=this.el("ts-chart-legend");
    holder.replaceChildren(); legend.replaceChildren();
    const stale=!this.series || this.series.revision!==this.revision;
    const items=this.points.map((p,i)=>({point:p, index:i, s:this.seriesOf(i)})).filter(x=>x.s && x.s.count>0);
    holder.classList.toggle("empty", !items.length);
    if (!this.points.length) { meta.textContent="Add points to see the series the export will write."; return; }
    if (stale) { meta.textContent="Updating…"; return; }
    if (!items.length) { meta.textContent="No PS within the radius of the listed points."; return; }

    const days=asArray(this.series.days).map(Number);
    const numbers=list=>asArray(list).map(v=>v===null ? NaN : Number(v));
    const values=items.map(x=>numbers(x.s.values));
    const mean=days.map((_,t)=>{ const column=values.map(v=>v[t]).filter(Number.isFinite); return column.length ? column.reduce((a,b)=>a+b,0)/column.length : NaN; });
    const highlighted=items.findIndex(x=>x.index===this.selected);
    const single=items.length===1;
    // Spread of the PS behind the blue series: smallest to largest at each date.
    const banded=single ? 0 : highlighted;
    const band=banded>=0 && items[banded].s.count>1 ? {low:numbers(items[banded].s.low), high:numbers(items[banded].s.high)} : null;
    meta.textContent=single
      ? `${items[0].point.id} · mean of ${items[0].s.count} PS within ${items[0].point.radiusM} m`
      : `${items.length} points · mean of their series`;

    const all=values.flat().concat(band ? [...band.low, ...band.high] : []).filter(Number.isFinite);
    if (days.length<2 || !all.length) return;
    const W=320, H=160, L=34, R=8, T=8, B=22;
    const t1=Math.max(...days), y0=Math.min(0,...all), y1=Math.max(0,...all), pad=Math.max((y1-y0)*.08, 1);
    const lo=y0-pad, hi=y1+pad;
    const x=v=>L+v/Math.max(t1,1e-6)*(W-L-R), y=v=>T+(hi-v)/(hi-lo)*(H-T-B);
    const svg=svgNode("svg",{viewBox:`0 0 ${W} ${H}`, class:"ts-chart-svg", role:"img",
      "aria-label":single ? `Displacement of ${items[0].point.id}` : `Displacement of ${items.length} points and their mean`});
    // Zero, the lowest and the highest value; labels closer than 12 px to zero are dropped.
    [0, y0, y1].filter((v,i,a)=>a.indexOf(v)===i && (v===0 || Math.abs(y(v)-y(0))>=12)).forEach(v=>{
      svg.appendChild(svgNode("line",{x1:L, x2:W-R, y1:y(v), y2:y(v), class:v===0 ? "zero" : "grid"}));
      const label=svgNode("text",{x:L-5, y:y(v)+3.5, class:"tick", "text-anchor":"end"});
      label.textContent=`${v<0 ? "−" : ""}${Math.abs(v).toFixed(0)}`; svg.appendChild(label);
    });
    const start=new Date(`${this.series.firstDate}T00:00:00Z`);
    const dateAt=d=>new Date(start.getTime()+d*864e5);
    timeTicks(start, dateAt(t1)).forEach(tick=>{
      const d=(tick.date-start)/864e5, px=x(d);
      svg.appendChild(svgNode("line",{x1:px, x2:px, y1:T, y2:H-B, class:"grid"}));
      const label=svgNode("text",{x:px, y:H-6, class:"tick", "text-anchor":"middle"}); label.textContent=tick.label; svg.appendChild(label);
    });
    const line=(v, cls, dots)=>{
      const path=days.map((d,t)=>Number.isFinite(v[t]) ? `${x(d).toFixed(1)},${y(v[t]).toFixed(1)}` : null).filter(Boolean);
      const node=svgNode("polyline",{points:path.join(" "), class:cls}); svg.appendChild(node);
      if (dots) days.forEach((d,t)=>{ if (Number.isFinite(v[t])) svg.appendChild(svgNode("circle",{cx:x(d), cy:y(v[t]), r:1.8, class:`${cls}-dot`})); });
      return node;
    };
    if (band) {
      const upper=[], lower=[];
      days.forEach((d,t)=>{ if (Number.isFinite(band.low[t]) && Number.isFinite(band.high[t])) { upper.push(`${x(d).toFixed(1)},${y(band.high[t]).toFixed(1)}`); lower.unshift(`${x(d).toFixed(1)},${y(band.low[t]).toFixed(1)}`); } });
      if (upper.length>1) svg.appendChild(svgNode("polygon",{points:[...upper, ...lower].join(" "), class:"band"}));
    }
    if (single) {
      line(values[0], "series", true);
    } else {
      values.forEach((v,k)=>{ if (k!==highlighted) { const node=line(v, "member", false); const title=svgNode("title"); title.textContent=items[k].point.id; node.appendChild(title); } });
      line(mean, "mean", true);
      if (highlighted>=0) line(values[highlighted], "series", false);
    }
    holder.appendChild(svg);
    this.attachCursor(holder, svg, {days, dateAt, x, y, T, B, H, L, R, W,
      rows:single
        ? [{label:items[0].point.id, cls:"series", values:values[0], band}]
        : [{label:`Mean of ${items.length}`, cls:"mean", values:mean},
           ...(highlighted>=0 ? [{label:items[highlighted].point.id, cls:"series", values:values[highlighted], band}] : [])]});
    const key=(cls, text)=>{ const item=document.createElement("span"); item.className=`ts-key ${cls}`; item.textContent=text; legend.appendChild(item); };
    if (single) key("series", `${items[0].point.id}`);
    else {
      key("member", "Each point");
      key("mean", `Mean of ${items.length}`);
      if (highlighted>=0) key("series", items[highlighted].point.id);
    }
    if (band) key("band", `Range of its ${items[banded].s.count} PS`);
  }

  /**
   * Cursor on the chart: the mouse or the arrow keys pick the nearest date;
   * a rule, a dot per row and a readout show the values at that date.
   */
  attachCursor(holder, svg, c) {
    const rule=svgNode("line",{y1:c.T, y2:c.H-c.B, class:"cursor-rule"});
    const dots=c.rows.map(row=>svgNode("circle",{r:3.2, class:`cursor-dot ${row.cls}`}));
    const group=svgNode("g",{class:"cursor hidden"}); group.append(rule, ...dots); svg.appendChild(group);
    const readout=document.createElement("div"); readout.className="ts-readout hidden"; readout.setAttribute("aria-hidden","true");
    holder.appendChild(readout);
    const mm=v=>Number.isFinite(v) ? `${v<0 ? "−" : ""}${Math.abs(v).toFixed(1)} mm` : "—";
    let index=-1;
    const show=t=>{
      index=Math.max(0, Math.min(c.days.length-1, t));
      const px=c.x(c.days[index]);
      rule.setAttribute("x1",px); rule.setAttribute("x2",px);
      c.rows.forEach((row,k)=>{
        const v=row.values[index], ok=Number.isFinite(v);
        dots[k].classList.toggle("hidden", !ok);
        if (ok) { dots[k].setAttribute("cx",px); dots[k].setAttribute("cy",c.y(v)); }
      });
      readout.replaceChildren();
      const date=document.createElement("strong"); date.textContent=c.dateAt(c.days[index]).toISOString().slice(0,10); readout.appendChild(date);
      c.rows.forEach(row=>{
        const line=document.createElement("span"); line.className=`ts-readout-row ${row.cls}`;
        const range=row.band && Number.isFinite(row.band.low[index]) ? ` · ${mm(row.band.low[index])} to ${mm(row.band.high[index])}` : "";
        line.textContent=`${row.label} ${mm(row.values[index])}${range}`; readout.appendChild(line);
      });
      group.classList.remove("hidden"); readout.classList.remove("hidden");
      const scale=holder.clientWidth/c.W, left=px*scale;
      readout.style.left=`${Math.min(Math.max(left, readout.offsetWidth/2+2), holder.clientWidth-readout.offsetWidth/2-2)}px`;
      holder.setAttribute("aria-label", `${date.textContent}: ${[...readout.querySelectorAll("span")].map(n=>n.textContent).join(", ")}`);
    };
    const hide=()=>{ index=-1; group.classList.add("hidden"); readout.classList.add("hidden"); };
    const nearest=clientX=>{
      const box=svg.getBoundingClientRect(), vx=(clientX-box.left)/box.width*c.W;
      let best=0; c.days.forEach((d,t)=>{ if (Math.abs(c.x(d)-vx)<Math.abs(c.x(c.days[best])-vx)) best=t; });
      return best;
    };
    svg.addEventListener("pointermove", event=>show(nearest(event.clientX)));
    svg.addEventListener("pointerleave", hide);
    holder.tabIndex=0; holder.setAttribute("role","group");
    holder.onkeydown=event=>{
      const step={ArrowLeft:-1, ArrowRight:1}[event.key];
      if (event.key==="Escape") { hide(); return; }
      if (event.key==="Home" || event.key==="End") { event.preventDefault(); show(event.key==="Home" ? 0 : c.days.length-1); return; }
      if (!step) return;
      event.preventDefault(); show(index<0 ? (step>0 ? 0 : c.days.length-1) : index+step);
    };
    holder.onblur=hide;
  }

  /** Handle the TsPickerData event sent by MATLAB. */
  receive(data) {
    this.busy=false;
    if (!data?.ok) {
      this.message(data?.message || "Operation failed.", true);
    } else {
      if (data.action==="load") {
        this.loaded=true; this.map.points=matrixRows(data.points); this.limit=Number(data.rateLimit)||1;
        this.points=asArray(data.list).map(p=>this.payloadPoint(p));
        this.selected=-1;
        renderRateHistogram(this.el("ts-histogram"), this.map.points.map(row=>row[2]), this.limit, {total:Number(data.pointCount)});
        this.el("ts-summary").textContent=`${Number(data.pointCount).toLocaleString("en-US")} PS · ${data.dateCount} dates · ${data.firstDate} → ${data.lastDate} · ${data.valueType}`;
        this.fit(); this.listChanged();
      }
      if (data.action==="snap" && data.point) {
        this.addPoint(Number(data.point.lon), Number(data.point.lat));
        data.message=`Added PS ${Number(data.point.index).toLocaleString("en-US")} · ${Number(data.point.rate).toFixed(2)} mm/yr · ${Math.round(data.point.distanceM)} m from the click.`;
      }
      if (data.action==="series" && this.requested && Number(data.revision)===this.requested.revision && this.requested.revision===this.revision) {
        const items=new Array(this.points.length);
        asArray(data.series).forEach((s,k)=>{ items[this.requested.indices[k]]={count:Number(s.count), values:asArray(s.values), low:asArray(s.low), high:asArray(s.high), rate:s.rate===null ? NaN : Number(s.rate)}; });
        this.series={revision:this.revision, days:asArray(data.days), firstDate:data.firstDate, items};
        this.renderList(); this.renderChart();
      }
      if (data.action==="import" && !data.cancelled) {
        this.points=asArray(data.list).map(p=>this.payloadPoint(p));
        this.selected=-1; this.listChanged();
        if (this.points.length) this.map.fitRows(this.points.map(p=>[p.lon,p.lat]));
      }
      if (data.message) this.message(data.message);
    }
    this.controls();
    if (this.seriesPending || (this.loaded && this.requested && this.requested.revision!==this.revision && !this.seriesTimer)) this.requestSeries();
  }
}

/** LOS rate as signed text with one decimal, e.g. "−3.2". */
function formatRate(value) { const text=Math.abs(value).toFixed(1); return value<0 && text!=="0.0" ? `−${text}` : text; }

/**
 * Date ticks between START and END: years when the series spans more than
 * about 18 months, otherwise months; at most six, evenly thinned.
 */
function timeTicks(start, end) {
  const ticks=[], months=["Jan","Feb","Mar","Apr","May","Jun","Jul","Aug","Sep","Oct","Nov","Dec"];
  const spanMonths=(end-start)/(864e5*30.44);
  if (spanMonths>18) {
    for (let year=start.getUTCFullYear()+1; year<=end.getUTCFullYear(); year+=1) ticks.push({date:new Date(Date.UTC(year,0,1)), label:String(year)});
  } else {
    const every=spanMonths>8 ? 3 : 1;
    let cursor=new Date(Date.UTC(start.getUTCFullYear(), start.getUTCMonth()+1, 1));
    while (cursor<=end) {
      if (cursor.getUTCMonth()%every===0) ticks.push({date:cursor, label:cursor.getUTCMonth()===0 ? String(cursor.getUTCFullYear()) : months[cursor.getUTCMonth()]});
      cursor=new Date(Date.UTC(cursor.getUTCFullYear(), cursor.getUTCMonth()+1, 1));
    }
  }
  const step=Math.ceil(ticks.length/6);
  return ticks.filter((_,i)=>i%step===0);
}
