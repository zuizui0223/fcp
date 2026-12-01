#!/usr/bin/env node
/* Deterministic vector figures from frozen numerical receipts. Node.js >=18. */
const fs = require("node:fs");
const path = require("node:path");
const root = path.resolve(__dirname, "../..");
const inputs = {
  "phylo": "results/fcp4475_climate_landscape_phylogenetic_verified_20261129.json",
  "pair": "results/fcp4475_pairwise_climate_distance_verified_20261129.json",
  "comp": "results/fcp4475_spatial_climate_components_verified_20261130.json",
  "own": "results/fcp4475_spatial_climate_transfer_verified_20261201.json",
  "pool": "results/fcp4475_pooled_climate_transfer_verified_20261201.json"
};
function renderFigures(r) {
  const INK="#202A33",MUTED="#59636C",GRID="#DCE1E4",THERM="#BC642A",MOIST="#347EA4",SHARED="#287D75",GRAY="#6F7983";
  const esc=s=>String(s).replaceAll("&","&amp;").replaceAll("<","&lt;").replaceAll(">","&gt;").replaceAll('"',"&quot;");
  function canvas(w,h,title,description) {
    let a=[`<svg xmlns="http://www.w3.org/2000/svg" width="${w}" height="${h}" viewBox="0 0 ${w} ${h}" role="img" aria-labelledby="title desc"><title id="title">${esc(title)}</title><desc id="desc">${esc(description)}</desc><rect width="${w}" height="${h}" fill="#FFFFFF"/>`];
    const text=(x,y,s,{size=18,weight=400,anchor="start",fill=INK}={})=>a.push(`<text x="${x}" y="${y}" font-family="Arial, Helvetica, sans-serif" font-size="${size}" font-weight="${weight}" text-anchor="${anchor}" fill="${fill}">${esc(s)}</text>`);
    const line=(x1,y1,x2,y2,stroke=INK,width=1,dash="")=>a.push(`<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="${stroke}" stroke-width="${width}"${dash?` stroke-dasharray="${dash}"`:""}/>`);
    const circle=(x,y,fill,r=5)=>a.push(`<circle cx="${x}" cy="${y}" r="${r}" fill="${fill}" stroke="#FFFFFF" stroke-width="1"/>`);
    const dot=(x,y,fill,r=5)=>a.push(`<circle cx="${x}" cy="${y}" r="${r}" fill="${fill}"/>`);
    return {a,text,line,circle,dot,finish:()=>a.join("\n")+"\n</svg>\n"};
  }
  function forest(c,o) {
    const {x,y,w,h,letter,title,subtitle,rows,min,max,ticks,xlabel,tickFormat=(v)=>String(v),labelWidth=220}=o;
    c.text(x,y+20,letter,{size:23,weight:700});c.text(x+30,y+20,title,{size:20,weight:700});
    c.text(x+30,y+45,subtitle,{size:16,fill:MUTED});
    const l=x+labelWidth,r=x+w-13, top=y+67, bottom=y+h-54;
    const scale=v=>l+(v-min)/(max-min)*(r-l);
    if(!(r>l&&bottom>top))throw Error("invalid panel dimensions");
    for(const t of ticks){
      c.line(scale(t),top-4,scale(t),bottom+1,t===0?MUTED:GRID,t===0?1.4:1,t===0?"4 4":"");
      c.text(scale(t),bottom+23,tickFormat(t),{size:15,anchor:"middle",fill:MUTED});
    }
    c.line(l,bottom+1,r,bottom+1,GRID);
    for(let i=0;i<rows.length;i++){
      const q=rows[i], yy=top+(i+.5)*(bottom-top)/rows.length;
      if(![q.est,q.lo,q.hi].every(Number.isFinite)||q.lo<min-1e-9||q.hi>max+1e-9||q.est<q.lo||q.est>q.hi)throw Error(`bad range ${title} ${q.label}: ${JSON.stringify(q)}`);
      c.text(x+6,yy+5,q.label,{size:17,fill:INK});
      c.line(scale(q.lo),yy,scale(q.hi),yy,q.color,2.5);
      c.line(scale(q.lo),yy-4,scale(q.lo),yy+4,q.color,1.6);c.line(scale(q.hi),yy-4,scale(q.hi),yy+4,q.color,1.6);
      c.circle(scale(q.est),yy,q.color,5.5);
    }
    c.text((l+r)/2,bottom+44,xlabel,{size:16,anchor:"middle",fill:MUTED});
  }
  function row(label,est,interval,color,scale=1){return {label,est:est*scale,lo:interval[0]*scale,hi:interval[1]*scale,color}}
  if(r.phylo.matched_exact!==780||r.pair.all_eligible.n!==2039||r.comp.all_eligible.n!==1640||r.own.primary_analog.n!==1853||r.pool.primary.n!==1853||r.own.primary_analog.test_photos!==59023||r.pool.primary.analog_test_photos!==59023)throw Error("unexpected denominators");
  const a=[];
  for(const t of ["categorical","continuous"])for(const km of [50,250])for(const e of r.phylo.results[`${t}_${km}`].full.coefficients){
    a.push(row(`${t==="categorical"?"4-colour":"9-colour"} ${km} km · ${e.axis==="thermal"?"T":"M"}`,e.pgls,[e.family8_lo,e.family8_hi],e.axis==="thermal"?THERM:MOIST,100))
  }
  const b=[];for(const t of ["categorical","continuous"])for(const [key,l,col] of [["thermal","T",THERM],["moisture","M",MOIST],["thermal_minus_moisture","T − M",GRAY]]){
    const e=r.pair.all_eligible.effects[`${t}_${key}`];
    b.push(row(`${t==="categorical"?"4-colour":"9-colour"} · ${l}`,e.species_equal_mean,e.bonferroni6_approx95,col,100))
  }
  const comp=(t)=>["observed","thermal","moisture","remaining"].map((k,i)=>{
    const e=r.comp.all_eligible.effects[`${t}_${k}_250`];return row(["Observed","Thermal","Moisture","Remaining"][i],e.species_equal_mean,e.bonferroni8_approx95,[INK,THERM,MOIST,GRAY][i],100)
  });
  const f2=canvas(1120,784,"Climate and geographic colour organization","Four forest plots showing family-adjusted intervals for thermal and moisture climate partition, pairwise climate distances, and additive spatial contrasts. Values multiplied by 100; categorical values are percentage points, continuous values are scaled dissimilarity units.");
  f2.text(20,30,"Climate associations with geographic colour organization",{size:25,weight:700});
  f2.text(20,54,"T = thermal; M = moisture. Points: estimates; bars: within-family adjusted 95% intervals.",{size:17,fill:MUTED});
  forest(f2,{x:20,y:77,w:530,h:372,letter:"a",title:"Climate partition (PGLS)",subtitle:"780 species · 455 genera · family of 8",rows:a,min:-3,max:2.5,ticks:[-3,-2,-1,0,1,2],xlabel:"Coefficient × 100",labelWidth:225});
  forest(f2,{x:570,y:77,w:530,h:372,letter:"b",title:"Within-species climate distance",subtitle:"2,039 species · 902 genera · family of 6",rows:b,min:-.5,max:1,ticks:[-.5,0,.5,1],xlabel:"Coefficient × 100",labelWidth:220,tickFormat:v=>v.toFixed(1)});
  forest(f2,{x:20,y:465,w:530,h:288,letter:"c",title:"Four-category spatial contrast",subtitle:"1,640 species · 250 km · family of 8",rows:comp("categorical"),min:-.4,max:2.3,ticks:[0,.5,1,1.5,2],xlabel:"Difference (percentage points)",labelWidth:190,tickFormat:v=>v.toFixed(1)});
  forest(f2,{x:570,y:465,w:530,h:288,letter:"d",title:"Nine-palette spatial contrast",subtitle:"Same 1,640 species · 250 km · family of 8",rows:comp("continuous"),min:-.2,max:1.5,ticks:[0,.5,1,1.5],xlabel:"Hellinger dissimilarity difference × 100",labelWidth:190,tickFormat:v=>v.toFixed(1)});
  f2.text(20,777,"Panels c–d: signed fitted components and remainder; not a causal or variance decomposition.",{size:15,fill:MUTED});
  const f3=canvas(1120,861,"Regional prediction with species-specific and shared climate slopes","Same 1853 species and 59023 climate-analog test photographs. Means and paired gain intervals are shown, including magnified shared climate increment relative to the geography baseline.");
  f3.text(20,30,"Predicting colour in geographically held-out regions",{size:25,weight:700});
  f3.text(20,54,"1,853 species · 848 genera · 59,023 climate-analog photographs · 250-km focal-species buffer",{size:17,fill:MUTED});
  const modelNames=[["season","Season only",GRAY],["geography","Season + geography",GRAY],["original","Species-specific climate",THERM],["pooled","Other-genus shared climate",SHARED]];
  function losses(x,y,t,letter,min,max,ticks){
    f3.text(x,y+20,letter,{size:23,weight:700});f3.text(x+30,y+20,t==="categorical"?"Four-category loss":"Nine-palette loss",{size:20,weight:700});
    f3.text(x+30,y+44,"Lower loss is better · species-equal means",{size:16,fill:MUTED});
    const l=x+265,rr=x+448,bottom=y+181,top=y+61,sc=v=>l+(v-min)/(max-min)*(rr-l);
    for(const tick of ticks){f3.line(sc(tick),top,sc(tick),bottom,GRID);f3.text(sc(tick),bottom+23,tick.toFixed(3),{size:14,anchor:"middle",fill:MUTED})}
    f3.line(l,bottom,rr,bottom,GRID);
    modelNames.forEach(([k,label,col],i)=>{
      const v=r.pool.primary.mean_losses[`${t}_${k}`];if(v<min||v>max)throw Error("loss outside axis");
      const yy=top+15+i*30;f3.text(x+4,yy+5,label,{size:16});f3.dot(sc(v),yy,col,5.5);f3.text(x+526,yy+5,v.toFixed(6),{size:15,anchor:"end",fill:INK});
    });
  }
  losses(20,77,"categorical","a",.11,.13,[.11,.12,.13]);losses(570,77,"continuous","b",.065,.08,[.065,.07,.075,.08]);
  function gains(t){
    const u=r.own.primary_analog.effects,v=r.pool.primary.effects;
    return [["Species-specific · geo",u[`${t}_gain_vs_geography`],THERM],["Species-specific · season",u[`${t}_gain_vs_season`],THERM],["Shared · geo",v[`${t}_gain_vs_geography`],SHARED],["Shared · season",v[`${t}_gain_vs_season`],SHARED]].map(([l,e,c])=>row(l,e.species_equal_mean_loss_reduction,e.bonferroni4_approx95,c,1000));
  }
  forest(f3,{x:20,y:300,w:530,h:278,letter:"c",title:"Four-category paired gains",subtitle:"Reference loss − climate-model loss",rows:gains("categorical"),min:-17,max:2,ticks:[-15,-10,-5,0],xlabel:"Loss reduction × 1,000",labelWidth:245});
  forest(f3,{x:570,y:300,w:530,h:278,letter:"d",title:"Nine-palette paired gains",subtitle:"Reference loss − climate-model loss",rows:gains("continuous"),min:-13,max:1.5,ticks:[-10,-5,0],xlabel:"Loss reduction × 1,000",labelWidth:245});
  function zoom(t){
    const e=r.pool.primary.effects[`${t}_gain_vs_geography`];return [row("Shared climate",e.species_equal_mean_loss_reduction,e.bonferroni4_approx95,SHARED,1e6)]
  }
  forest(f3,{x:20,y:598,w:530,h:188,letter:"e",title:"Magnified shared increment",subtitle:"Four-category · relative to geography",rows:zoom("categorical"),min:-10,max:80,ticks:[0,20,40,60,80],xlabel:"Loss reduction × 1,000,000",labelWidth:185});
  forest(f3,{x:570,y:598,w:530,h:188,letter:"f",title:"Magnified shared increment",subtitle:"Nine-palette · relative to geography",rows:zoom("continuous"),min:-10,max:80,ticks:[0,20,40,60,80],xlabel:"Loss reduction × 1,000,000",labelWidth:185});
  f3.text(20,815,"Panels c–f: approximate four-comparison family intervals within each fitted model analysis.",{size:16,fill:MUTED});
  f3.text(20,840,"Positive gains indicate lower loss. Shared slopes omit the focal genus; uncertainty is conditional on fitted priors.",{size:16,fill:MUTED});
  return {"Figure_2_climate_organization.svg":f2.finish(),"Figure_3_regional_prediction.svg":f3.finish()};
}
const receipts = Object.fromEntries(Object.entries(inputs).map(([k,p])=>[k,JSON.parse(fs.readFileSync(path.join(root,p),"utf8"))]));
const out = path.join(root,"manuscripts","climate_colour_20261201");
fs.mkdirSync(out,{recursive:true});
for (const [name,svg] of Object.entries(renderFigures(receipts))) {
  const target=path.join(out,name);
  if(process.argv.includes("--check")) {if(fs.readFileSync(target,"utf8")!==svg)throw Error("Figure differs: "+name);}
  else fs.writeFileSync(target,svg);
  console.log(name+" "+(process.argv.includes("--check")?"verified":"rendered"));
}
