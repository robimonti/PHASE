"use strict";

/**
 * Histogram of LOS rates under a StaMPS map. It doubles as the colour
 * legend: the bars span −LIMIT…+LIMIT with the map's colours, and the PS
 * beyond the limit are counted at each end. A line marks the median and
 * the caption gives the median and the 5–95 % range.
 *
 * renderRateHistogram(CONTAINER, VALUES, LIMIT, {total}) draws into
 * CONTAINER; TOTAL is the number of PS in the dataset when VALUES is a
 * sample of it.
 */
function renderRateHistogram(container, values, limit, options={}) {
  container.replaceChildren();
  const rates=values.map(Number).filter(Number.isFinite).sort((a,b)=>a-b);
  if (!rates.length || !(limit>0)) { container.classList.add("hidden"); return; }
  container.classList.remove("hidden");
  const quantile=q=>{ const i=(rates.length-1)*q, lo=Math.floor(i), hi=Math.ceil(i); return rates[lo]+(rates[hi]-rates[lo])*(i-lo); };
  const median=quantile(.5), p5=quantile(.05), p95=quantile(.95);
  const bins=32, width=2*limit/bins, counts=new Array(bins).fill(0);
  let below=0, above=0;
  rates.forEach(v=>{
    if (v<-limit) below+=1; else if (v>limit) above+=1;
    else counts[Math.min(bins-1, Math.floor((v+limit)/width))]+=1;
  });
  const peak=Math.max(...counts, 1);
  const W=320, H=46, L=22, R=22, T=4, B=14, plotW=W-L-R, barW=plotW/bins;
  const x=v=>L+(v+limit)/(2*limit)*plotW;
  const svg=svgNode("svg",{viewBox:`0 0 ${W} ${H}`, class:"rate-histogram-svg", role:"img",
    "aria-label":`LOS rate histogram: median ${signed(median)} mm/yr, 90 % of the PS between ${signed(p5)} and ${signed(p95)} mm/yr`});
  counts.forEach((count,i)=>{
    if (!count) return;
    const h=Math.max(1.5, Math.sqrt(count/peak)*(H-T-B));
    const bar=svgNode("rect",{x:L+i*barW+.4, y:H-B-h, width:Math.max(barW-.8, .6), height:h, rx:.8,
      fill:velocityColour(-limit+(i+.5)*width, limit), class:"bar"});
    const title=svgNode("title"); title.textContent=`${signed(-limit+i*width)} to ${signed(-limit+(i+1)*width)} mm/yr: ${count.toLocaleString("en-US")} PS`;
    bar.appendChild(title); svg.appendChild(bar);
  });
  svg.appendChild(svgNode("line",{x1:L, x2:W-R, y1:H-B+.5, y2:H-B+.5, class:"base"}));
  if (Math.abs(median)<=limit) svg.appendChild(svgNode("line",{x1:x(median), x2:x(median), y1:T, y2:H-B, class:"median"}));
  const text=(px, label, anchor, cls="tick")=>{ const node=svgNode("text",{x:px, y:H-3, class:cls, "text-anchor":anchor}); node.textContent=label; svg.appendChild(node); };
  text(x(-limit), signed(-limit), "middle"); text(x(0), "0", "middle"); text(x(limit), signed(limit), "middle");
  if (below) { const node=svgNode("text",{x:L-3, y:H-B-2, class:"outside", "text-anchor":"end"}); node.textContent=`‹${compact(below)}`; svg.appendChild(node); }
  if (above) { const node=svgNode("text",{x:W-R+3, y:H-B-2, class:"outside", "text-anchor":"start"}); node.textContent=`${compact(above)}›`; svg.appendChild(node); }
  const caption=document.createElement("p"); caption.className="rate-histogram-caption";
  const sample=options.total && options.total>rates.length ? ` · sample of ${rates.length.toLocaleString("en-US")} of ${Number(options.total).toLocaleString("en-US")} PS` : "";
  caption.innerHTML=`<strong>LOS rate [mm/yr]</strong> Median ${signed(median)} · 90 % between ${signed(p5)} and ${signed(p95)}${sample}`;
  container.append(svg, caption);

  function signed(v) { const t=Math.abs(v).toFixed(1); return v<0 && t!=="0.0" ? `−${t}` : v>0 && t!=="0.0" ? `+${t}` : "0.0"; }
  function compact(n) { return n>=1000 ? `${(n/1000).toFixed(n>=10000 ? 0 : 1)}k` : String(n); }
}
