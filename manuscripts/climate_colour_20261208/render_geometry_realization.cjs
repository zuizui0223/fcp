#!/usr/bin/env node
const fs=require("node:fs"),path=require("node:path"),crypto=require("node:crypto");
const root=path.resolve(__dirname,"../..");
const inputs=[
  [
    "results/polymorphism_h2_third_cohort_prospective_white_axis_20260917/result.json",
    "e82d6ae72b4f4d190310c2a4b06d107347402e22"
  ],
  [
    "results/fcp_original_447500_five_cohort_verified_reporting_20261018.json",
    "96baedef24f49adc3712f872e761aabcf1acd779"
  ],
  [
    "results/fcp_axis_realization_recurrence_verified_20261210.json",
    "b1a59b55e0245871288539f416594b87d3f4dffe"
  ],
  [
    "results/fcp_axis_representation_bridge_verified_20261210.json",
    "11b2f626e94c9792fefbdfbc3e13fed840c97b00"
  ]
];
function render(r){
 const [p,e,a,b]=r, P=p.thresholds.primary_0_10,E=e.fixed_white_axis.primary_0_10,A=a.axis_comparison,B=b.matched_two_representations,L=b.four_representation_ladder,M=a.calibration_moderation;
 if(P.species!==158||E.species!==1223||A.categorical.taxa_both_axes!==717||A.continuous.taxa_both_axes!==909||B.taxa!==676||L.taxa!==653||M.taxa!==178)throw Error("receipt denominators");
 const W=1120,H=820,ink="#202A33",mut="#586671",grid="#DFE4E8",teal="#287D75",purple="#795B98",blue="#367BA3";
 const out=[`<svg xmlns="http://www.w3.org/2000/svg" width="${W}" height="${H}" viewBox="0 0 ${W} ${H}" role="img"><title>Recurring colour-space geometry and geographic realization</title><desc>Four panels: original structured null comparison, opportunity-normalized recurrence contrasts, matched colour representations, and historical W moderation. Null ranges and confidence intervals are different.</desc><rect width="${W}" height="${H}" fill="white"/>`];
 const esc=x=>String(x).replaceAll("&","&amp;").replaceAll("<","&lt;").replaceAll(">","&gt;");
 const txt=(x,y,s,sz=18,wt=400,anch="start",col=ink)=>out.push(`<text x="${x}" y="${y}" font-family="Arial, Helvetica, sans-serif" font-size="${sz}" font-weight="${wt}" text-anchor="${anch}" fill="${col}">${esc(s)}</text>`);
 const line=(x1,y1,x2,y2,c=ink,w=1,d="")=>out.push(`<line x1="${x1}" y1="${y1}" x2="${x2}" y2="${y2}" stroke="${c}" stroke-width="${w}"${d?` stroke-dasharray="${d}"`:""}/>`);
 const dot=(x,y,c,open=false)=>out.push(`<circle cx="${x}" cy="${y}" r="6" fill="${open?"white":c}" stroke="${c}" stroke-width="2"/>`);
 const header=(x,y,k,t,sub)=>{txt(x,y,k,25,700);txt(x+30,y,t,21,700);txt(x+30,y+27,sub,17,400,"start",mut)};
 function axis(l,r,t,bt,lo,hi,ticks,lab){
  const scale=v=>l+(v-lo)/(hi-lo)*(r-l);
  for(const v of ticks){line(scale(v),t,scale(v),bt,v===0?mut:grid,v===0?1.8:1,v===0?"5 4":"");txt(scale(v),bt+23,v.toFixed(2),16,400,"middle",mut)}
  line(l,bt,r,bt,grid);txt((l+r)/2,bt+46,lab,17,400,"middle",mut);return scale;
 }
 function interval(sc,y,lo,hi,est,c,open=false){line(sc(lo),y,sc(hi),y,c,2.5);line(sc(lo),y-5,sc(lo),y+5,c,2);line(sc(hi),y-5,sc(hi),y+5,c,2);dot(sc(est),y,c,open)}
 header(18,34,"a","Recurring white/rest direction","Fixed W · 999 structured null worlds");
 let sc=axis(195,535,85,285,.41,.55,[.42,.46,.50,.54],"Squared alignment W");
 [P,E].forEach((v,i)=>{let y=130+88*i;txt(22,y-8,i?"Pooled":"Prospective",19,600);txt(22,y+15,`${v.species.toLocaleString("en-US")} species`,17,400,"start",mut);interval(sc,y,v.structured_null_summary.q025,v.structured_null_summary.q975,v.structured_null_summary.q50,mut,true);dot(sc(v.observed_W),y,teal);txt(sc(v.observed_W),y-13,v.observed_W.toFixed(3),17,600,"middle",teal)});
 dot(32,363,mut,true);txt(47,369,"Null median and central range",17);dot(310,363,teal);txt(325,369,"Observed",17);
 header(568,34,"b","Relative temporal recurrence","White minus other; paired contrasts");
 sc=axis(793,1100,85,285,-.035,.075,[-.02,0,.02,.04,.06],"Relative recurrence difference");
 const dif=B.contrasts.hard4_minus_sqrt9;
 const q=[[A.categorical.matched_mean_relative_difference,A.categorical.family2_difference_interval,"4 categories · 717",blue],[A.continuous.matched_mean_relative_difference,A.continuous.family2_difference_interval,"9 palettes · 909",teal],[dif.estimate,dif.interval,"4 minus 9 · 676",purple]];
 q.forEach(([v,ci,label,col],i)=>{const y=116+68*i;txt(574,y+5,label,18);interval(sc,y,ci[0],ci[1],v,col)});
 txt(574,363,"First two: family-two intervals;",16,400,"start",mut);txt(574,385,"third: matched difference of differences.",16,400,"start",mut);
 header(18,431,"c","Same-species colour representations","653 species · descriptive means");
 sc=axis(195,535,482,697,0,.06,[0,.02,.04,.06],"White minus other recurrence");
 ["categorical","soft4","soft9","continuous"].forEach((k,i)=>{const y=508+49*i,v=L.means[k+"_relative_difference"];txt(22,y+6,["Hard 4","Soft 4","Raw 9","Square-root 9"][i],18);line(sc(0),y,sc(v),y,grid,4);dot(sc(v),y,blue);txt(sc(v)+12,y+5,v.toFixed(3),17,600)});
 header(568,431,"d","Earlier W and later geography","178 species · disjoint observed periods");
 sc=axis(795,1100,482,697,-.04,.02,[-.04,-.02,0,.02],"Slope per +0.1 W");
 txt(574,594,"Historical W",19,600);interval(sc,588,M.interval95[0],M.interval95[1],M.slope_per_W_point1,purple);
 txt(18,780,"Panels b and d: genus-bootstrap intervals. Panel c: descriptive means, not four significance tests.",17,400,"start",mut);
 txt(18,806,"Populations and estimands differ across panels; all use the same photographic source.",17,400,"start",mut);
 return out.join("\n")+"\n</svg>\n";
}
const receipts=inputs.map(([p,h])=>{const b=fs.readFileSync(path.join(root,p));if(crypto.createHash("sha1").update(Buffer.from("blob "+b.length+"\0")).update(b).digest("hex")!==h)throw Error("source blob mismatch: "+p);return JSON.parse(b.toString("utf8"))});
const target=path.join(__dirname,"Figure_1_geometry_realization.svg"),s=render(receipts);if(process.argv.includes("--check")){if(fs.readFileSync(target,"utf8")!==s)throw Error("figure differs from frozen receipts");console.log("FCP_GEOMETRY_REALIZATION_FIGURE_PASS")}else fs.writeFileSync(target,s);
