#!/usr/bin/env node
/* Deterministic figure from three exact source-verified receipts. */
const fs=require("node:fs"),path=require("node:path"),crypto=require("node:crypto");
const root=path.resolve(__dirname,"../..");
const inputs=[
  [
    "results/fcp_geographic_colour_persistence_verified_20261206.json",
    "9b740d14ffbecd45cc867b262c68460f630938de"
  ],
  [
    "results/fcp_persistent_colour_climate_components_verified_20261207.json",
    "d1a879cb2e6f968c8afd37a5123e3f78979d1754"
  ],
  [
    "results/fcp_persistence_geographic_leverage_verified_20261208.json",
    "7c33b0fd5a7c19c6714a2c5f9d08b128ecb9690f"
  ]
];
function render(recurrence,climate,leverage){
 const r=recurrence.result,c=climate.result,l=leverage.deletion;
 if(r.taxa!==1332||r.genera!==680||c.taxa!==115||c.genera!==92||l["2000"].blocks!==48||l["500"].blocks!==192||leverage.parent_taxa_reproduced!==1332)throw Error("Unexpected denominators");
 if(recurrence.source_sha256!==climate.photo_sha256||recurrence.source_sha256!==leverage.photo_sha256||climate.parent_species_ledger_sha256!==leverage.parent_species_ledger_sha256)throw Error("source mismatch");
 const I="#23313C",M="#5C6871",G="#DEE4E7",BLUE="#367BA3",TEAL="#287D75",ORANGE="#C2713D",GRAY="#D2D9DD";
 const W=1100,H=710, a=[`<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img" aria-labelledby="title desc"><title id="title">Temporal recurrence of geographic flower-colour contrasts</title><desc id="desc">Four panels show cross-era alignment with adjusted genus-bootstrap intervals, species-level signs, geographic block deletion ranges, and the joint residual climate component in a restricted subset. Deletion ranges are not confidence intervals.</desc><rect width="${W}" height="${H}" fill="white"/>`];
 const esc=s=>String(s).replaceAll("&","&amp;").replaceAll("<","&lt;").replaceAll(">","&gt;").replaceAll('"',"&quot;");
 function txt(x,y,s,sz=18,wt=400,anchor="start",fill=I){a.push(`<text x="${x}" y="${y}" font-family="Arial, Helvetica, sans-serif" font-size="${sz}" font-weight="${wt}" text-anchor="${anchor}" fill="${fill}">${esc(s)}</text>`)}
 function line(x1,y1,x2,y2,stroke=I,sw=1,dash=""){a.push(`<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="${stroke}" stroke-width="${sw}"${dash?` stroke-dasharray="${dash}"`:""}/>`)}
 function dot(x,y,col,r=5.5){a.push(`<circle cx="${x}" cy="${y}" r="${r}" fill="${col}" stroke="#FFFFFF" stroke-width="1"/>`)}
 function rect(x,y,w,h,col){if(w>0)a.push(`<rect x="${x}" y="${y}" width="${w}" height="${h}" fill="${col}"/>`)}
 function header(x,y,letter,title,sub){txt(x,y,letter,23,700);txt(x+30,y,title,20,700);txt(x+30,y+28,sub,16,400,"start",M)}
 function forest({x,y,w,h,rows,min,max,ticks,labelWidth=170,xlabel,mark="point"}){
   const L=x+labelWidth,R=x+w-12,T=y+10,B=y+h-52;
   const sc=v=>L+(v-min)/(max-min)*(R-L);
   for(const t of ticks){line(sc(t),T,sc(t),B,t===0?M:G,t===0?1.6:1,t===0?"5 4":"");txt(sc(t),B+23,t.toFixed(1),15,400,"middle",M)}
   line(L,B,R,B,G);
   rows.forEach((q,i)=>{
     if(![q.lo,q.hi].every(Number.isFinite)||q.lo>q.hi||q.lo<min-1e-10||q.hi>max+1e-10)throw Error("Range outside axis");
     const Y=T+(i+.5)*(B-T)/rows.length;
     txt(x+4,Y+5,q.label,17);
     line(sc(q.lo),Y,sc(q.hi),Y,q.col,3);
     line(sc(q.lo),Y-5,sc(q.lo),Y+5,q.col,2);line(sc(q.hi),Y-5,sc(q.hi),Y+5,q.col,2);
     if(mark==="point"){if(!(q.est>=q.lo&&q.est<=q.hi))throw Error("invalid interval");dot(sc(q.est),Y,q.col);}
   });
   txt((L+R)/2,B+45,xlabel,16,400,"middle",M)
 }
 const keys=[["categorical","4 categories",BLUE],["continuous","9 palettes",TEAL]];
 const scale=100;
 header(18,32,"a","Cross-era alignment","1,332 species · 680 genera");
 forest({x:18,y:81,w:525,h:200,min:-.2,max:2,ticks:[0,.5,1,1.5,2],xlabel:"Mean cross-product × 100",rows:keys.map(([k,label,col])=>{const q=r.effects[k];return{label,col,est:q.cross*scale,lo:q.family2_interval[0]*scale,hi:q.family2_interval[1]*scale}})});
 header(565,32,"b","Species-level signs","Same 1,332 species");
 const L=718,BW=358;
 keys.forEach(([k,label],i)=>{
   const q=r.effects[k];const vals=[q.negative,q.zero,q.positive];if(vals.reduce((s,v)=>s+v,0)!==r.taxa)throw Error("sign denominator");
   const y=104+i*75;txt(570,y+22,label,17);let off=0;
   vals.forEach((v,j)=>{const width=v/r.taxa*BW;rect(L+off,y,width,31,[ORANGE,GRAY,TEAL][j]);if(width>30)txt(L+off+width/2,y+21,String(v),15,600,"middle",j===1?I:"#FFFFFF");off+=width;});
 });
 [[ORANGE,"Negative"],[GRAY,"Zero"],[TEAL,"Positive"]].forEach(([col,lab],i)=>{const x=680+131*i;rect(x,260,13,13,col);txt(x+19,271,lab,15,400,"start",M)});
 header(18,333,"c","Geographic block deletions","Re-estimated means; min–max ranges");
 const drows=[];for(const km of ["2000","500"]){for(const [k,label,col] of keys){const q=l[km].effects[k].renormalized;if(q.positive_blocks!==l[km].blocks)throw Error("Unexpected deletion sign");drows.push({label:`${km==="2000"?"2,000":"500"} km · ${k==="categorical"?"4":"9"}`,col,lo:q.min*scale,hi:q.max*scale})}}
 forest({x:18,y:382,w:525,h:290,min:0,max:1.5,ticks:[0,.5,1,1.5],xlabel:"Mean cross-product × 100",rows:drows,mark:"range"});
 header(565,333,"d","Joint climate component","Restricted panel: 115 species · 92 genera");
 forest({x:565,y:382,w:520,h:290,min:-.6,max:1,ticks:[-.5,0,.5,1],xlabel:"Mean cross-product component × 100",rows:keys.map(([k,label,col])=>{const q=c.effects[k];return{label,col,est:q.climate*scale,lo:q.climate_family2_interval[0]*scale,hi:q.climate_family2_interval[1]*scale}})});
 return a.join("\n")+"\n</svg>\n";
}
const values=inputs.map(([p,expected])=>{const b=fs.readFileSync(path.join(root,p));const h=crypto.createHash("sha1").update(Buffer.from("blob "+b.length+"\0")).update(b).digest("hex");if(h!==expected)throw Error("Git blob mismatch "+p);return JSON.parse(b.toString("utf8"));});
const target=path.join(__dirname,"Figure_2_temporal_recurrence.svg");const svg=render(...values);
if(process.argv.includes("--check")){if(fs.readFileSync(target,"utf8")!==svg)throw Error("Figure differs from receipts");console.log("FCP_TEMPORAL_FIGURE_REPLAY_PASS");}else fs.writeFileSync(target,svg);
