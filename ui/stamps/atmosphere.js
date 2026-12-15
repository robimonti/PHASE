"use strict";

/** Stable-area editing and controlled atmospheric assessment in the PSI hub. */
class PhaseAtmosphereView {
  constructor(sendEvent) {
    this.send=sendEvent; this.el=id=>document.getElementById(`atmosphere-${id}`);
    this.busy=false; this.loaded=false; this.available=false; this.point=1; this.limit=1; this.workDir="";
    this.map=new PhasePointMap(this.el("map"), {
      onTilesRequested:requests=>this.send("MapTilesRequested",{requests}),
      colourOf:row=>velocityColour(row[2],this.limit),
      describe:row=>`PS ${row[3]} · ${Number(row[2]).toFixed(2)} mm`,
      onPick:(lon,lat)=>this.pick(lon,lat),
      onPolygonChanged:polygon=>{ PhaseUI.config[this.areaField()]=polygon;markDirty();this.drawAreas(); },
      onDrawingChanged:drawing=>{
        this.el("draw").classList.toggle("hidden",drawing);this.el("finish").classList.toggle("hidden",!drawing);this.controls();
      },
    });
    const click=this.map.mapClick.bind(this.map);
    this.map.mapClick=event=>{if(event.target.closest?.(".map-vertex"))return;this.map.drawing ? PhaseMap.prototype.mapClick.call(this.map,event) : click(event);};
    this.cdsBusy=false;this.cdsChecked=false;
    this.el("era5-help").querySelectorAll("a").forEach((link,i)=>link.addEventListener("click",event=>{event.preventDefault();this.send("CdsOpenLink",{page:i===0?"profile":"licence"});}));
    this.el("cds-save").onclick=()=>this.cdsRequest("save");
    this.el("cds-test").onclick=()=>this.cdsRequest("test");
    this.el("role").onchange=()=>{this.map.cancelDrawing();this.drawAreas();};
    this.el("draw").onclick=()=>this.map.startDrawing();
    this.el("finish").onclick=()=>this.map.finishDrawing();
    this.el("clear").onclick=()=>{
      this.map.cancelDrawing();PhaseUI.config[this.areaField()]=[];markDirty();this.drawAreas();
    };
    this.el("load").onclick=()=>this.request("AtmosphereLoad");
    this.el("fit").onclick=()=>this.map.points.length ? this.map.fitRows(this.map.points) : this.map.fitToFootprints();
    this.el("compare").onclick=()=>{this.message("Building an independent correction-off branch. Steps 6–8 can take as long as a normal unwrapping run; progress appears in Run monitor.");this.request("AtmosphereCompare");};
    this.el("export").onclick=()=>this.request("AtmosphereExport");
    this.el("epoch").onchange=()=>this.request("AtmosphereLoad");
    this.el("layer").onchange=()=>this.request("AtmosphereLoad");
    this.el("gnss").onclick=()=>this.request("AtmosphereGnss",{independent:this.el("independent").checked});
  }
  cdsRequest(action){
    if(this.cdsBusy||this.busy||this.running)return;
    const token=this.el("cds-token").value;this.el("cds-token").value="";
    if(action==="save"&&!token.trim()){this.el("cds-status").textContent="Paste your personal access token first.";return;}
    this.cdsBusy=true;this.controls();this.el("cds-status").textContent=action==="status"?"Checking configuration…":"Verifying CDS authentication…";
    this.send("CdsSetup",action==="save"?{action,token}:{action});
  }
  cdsReceive(data){this.cdsBusy=false;this.cdsChecked=true;this.el("cds-token").value="";this.el("cds-status").textContent=data?.message||"CDS setup unavailable.";this.controls();}
  areaField() {return `atmosphere_${this.el("role").value}_polygon`;}
  setState(state) {
    if(this.workDir!==state.workDir || state.running) {this.loaded=false;this.available=false;this.map.points=[];this.gnssPoint=null;this.el("gnss-series").replaceChildren();}
    this.workDir=state.workDir;this.running=Boolean(state.running||state.atmosphereBusy);this.controls();
  }
  show() {
    this.el("era5-help").classList.toggle("hidden",PhaseUI.config.tropo_method!=="a_era5");
    if(PhaseUI.config.tropo_method==="a_era5"&&!this.cdsChecked&&!this.cdsBusy)this.cdsRequest("status");
    this.drawAreas();this.map.render();
    if(!this.loaded&&!this.busy&&!this.running)this.request("AtmosphereLoad");
  }
  drawAreas() {
    this.map.setPolygon(PhaseUI.config[this.areaField()]||[],false);
    const role=this.el("role").value,other=role==="estimation"?"validation":"estimation";
    const ring=matrixRows(PhaseUI.config[`atmosphere_${other}_polygon`]||[]);
    this.map.footprints=this.coverage||[];
    if(ring.length)this.map.footprints=[...this.map.footprints,{name:`${other} area`,coordinates:ring,selected:false}];
    this.el("area-note").textContent=role==="estimation"
      ? "Linear estimation area: known stable PS with a useful height range. Empty means the entire AOI. ERA5 and GACOS do not fit SAR phase in this area."
      : "Independent evaluation area: known stable PS excluded from linear estimation. Empty means insufficient evidence. Completed comparisons use the areas saved with that run.";
    this.map.render();
  }
  pick(lon,lat) {
    if(!this.available||this.busy)return;
    const target=this.map.screenAtGeo(lon,lat);
    let best=null,distance=144;
    for(const row of this.map.points){const p=this.map.screenAtGeo(row[0],row[1]),d=(p.x-target.x)**2+(p.y-target.y)**2;if(d<distance){distance=d;best=row;}}
    if(best){this.point=best[3];this.request("AtmosphereLoad");}
  }
  request(name,extra={}) {
    if(this.busy||this.running)return;
    this.busy=true;this.controls();collectVisibleForm();
    this.send(name,{...payload(),layer:this.el("layer").value,epoch:Number(this.el("epoch").value)||1,point:this.point,...extra});
  }
  controls() {
    const idle=!this.busy&&!this.running&&!this.cdsBusy;
    for(const name of ["cds-token","cds-save","cds-test"])this.el(name).disabled=!idle;
    for(const name of ["draw","finish","clear","load","role"])this.el(name).disabled=!idle;
    for(const name of ["compare","export","epoch","layer","gnss"])this.el(name).disabled=!idle||!this.available||this.map.drawing;
    for(const id of ["start-button","save-button","load-button"])document.getElementById(id).disabled=!idle;
  }
  message(text) {this.el("message").textContent=text;}
  receive(data) {
    this.busy=false;
    if(!data?.ok){this.message(data?.message||"Atmospheric assessment unavailable.");this.controls();return;}
    const first=!this.loaded;this.loaded=true;this.available=Boolean(data.available);
    this.el("results").classList.toggle("hidden",!this.available);
    if(data.footprints){this.coverage=asArray(data.footprints);this.map.setData(data);this.drawAreas();}
    if(this.available){
      this.limit=Number(data.limit)||1;this.map.points=matrixRows(data.points);this.point=data.point;
      const current=this.el("epoch").value;
      this.el("epoch").replaceChildren(...asArray(data.dates).map((date,i)=>{const o=document.createElement("option");o.value=i+1;o.textContent=date;return o;}));
      this.el("epoch").value=data.epoch||current||1;
      this.message([`Saved run: ${data.method||"TRAIN"}`,data.status,data.comparisonKind,...asArray(data.warnings),data.message||""].filter(Boolean).join(" · "));
      this.el("legend").textContent=`Blue −${this.limit.toFixed(1)} → white 0 → red +${this.limit.toFixed(1)} mm. Map points may be thinned for display; all PS enter the assessment.`;
      this.el("series").replaceChildren(atmosphereChart(asArray(data.timeDays),[data.before,data.after,data.removed],["Before","After","Removed (export)"]));
      this.el("point").textContent=`PS ${data.point} (${data.lonlat.map(v=>Number(v).toFixed(6)).join(", ")}) · velocity change ${formatAtmosphere(data.velocityChange)} mm/year · annual-amplitude change ${formatAtmosphere(data.annualAmplitudeChange)} mm. These changes are not automatic error flags.`;
      this.el("metrics").replaceChildren(...matrixRows(data.metrics).map((row,i)=>{
        const tr=document.createElement("tr");
        [data.dates[i],asArray(data.counts)[i],...row.slice(1,5).map(formatAtmosphere)].forEach(value=>{const td=document.createElement("td");td.textContent=value;tr.appendChild(td);});return tr;
      }));
      if(!data.gnss&&this.gnssPoint!==data.point)this.el("gnss-series").replaceChildren();
      if(data.gnss){this.gnssPoint=data.point;const g=data.gnss;this.el("gnss-series").replaceChildren(atmosphereChart(g.timeDays,[g.gnss,g.before,g.after],["GNSS","Before","After"]));}
    }else this.message(data.message||"Complete a TRAIN run to assess its correction.");
    this.drawAreas();if(first){if(this.map.points.length)this.map.fitRows(this.map.points);else this.map.fitToFootprints();}
    this.controls();
  }
}
function formatAtmosphere(value){return value!==null&&Number.isFinite(Number(value))?Number(value).toFixed(2):"—";}
/** Common axes for before/after/removed series; no fitted trend or rescaling. */
function atmosphereChart(times,series,labels){
  const svg=svgNode("svg",{viewBox:"0 0 900 230",class:"atmosphere-chart",role:"img","aria-label":"LOS displacement time series"});
  const values=series.flat(Infinity).filter(v=>v!==null&&Number.isFinite(v)).map(Number);
  if(times.length<2||!values.length)return svg;
  const x0=Number(times[0]),x1=Number(times[times.length-1]),lo=Math.min(0,...values),hi=Math.max(0,...values);
  const px=t=>55+800*(Number(t)-x0)/Math.max(x1-x0,1e-9),py=v=>185-145*(Number(v)-lo)/Math.max(hi-lo,1e-9);
  svg.appendChild(svgNode("line",{x1:55,x2:855,y1:py(0),y2:py(0),stroke:"#dce4ef","stroke-width":1}));
  for(const time of [x0,(x0+x1)/2,x1]){const tick=svgNode("text",{x:px(time),y:203,"text-anchor":"middle",fill:"#64748b"});tick.textContent=String(Math.round(time-x0));svg.appendChild(tick);}
  const colors=["#64748b","#3565cf","#e12b83"];
  series.forEach((ys,j)=>{
    const pts=asArray(ys).map((v,i)=>v!==null&&Number.isFinite(v)?`${px(times[i])},${py(v)}`:null);
    let segment=[];const flush=()=>{if(segment.length)svg.appendChild(svgNode("polyline",{points:segment.join(" "),fill:"none",stroke:colors[j],"stroke-width":2}));segment=[];};
    pts.forEach(p=>{if(p)segment.push(p);else flush();});flush();
    const label=svgNode("text",{x:55+j*235,y:20,fill:colors[j]});label.textContent=labels[j];svg.appendChild(label);
  });
  for(const [text,x,y] of [[`${lo.toFixed(1)} mm`,2,185],[`${hi.toFixed(1)} mm`,2,45],["Days from first acquisition",320,220]]){const t=svgNode("text",{x,y});t.textContent=text;svg.appendChild(t);}
  return svg;
}
