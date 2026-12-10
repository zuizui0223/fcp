#!/usr/bin/env node
const fs=require("node:fs"),path=require("node:path"),assert=require("node:assert/strict"),cp=require("node:child_process");
const dir=__dirname, root=path.resolve(dir,"../..");
const m=path.join(root,"manuscripts/FCP_INTEGRATED_GEOGRAPHIC_STRUCTURE_AND_CLIMATE_TRANSFER_20261201.md");
const s=path.join(dir,"Supporting_Information_December.md");
const text=fs.readFileSync(m,"utf8"),sup=fs.readFileSync(s,"utf8"),meta=JSON.parse(fs.readFileSync(path.join(dir,"editorial_preflight.json"),"utf8"));
function section(t,k){const h="\n## "+k+"\n",i=t.indexOf(h);assert.ok(i>=0,k);const u=t.slice(i+h.length),j=u.indexOf("\n## ");return (j<0?u:u.slice(0,j)).trim();}
function words(t){return t.replace(/^#{1,6} .+$/gm,"").trim().split(/\s+/).length;}
const sm=section(text,"Summary"),summary=sm.split("**Key words:**")[0].trim();
assert.equal(summary.split("\n").filter(x=>x.startsWith("- ")).length,4);
assert.equal(summary.replace(/^- /gm,"").trim().split(/\s+/).length,meta.summary_words);
assert.ok(meta.summary_words<=200);
const headings={Introduction:"Introduction",Methods:"Materials and Methods",Results:"Results",Discussion:"Discussion"};
const counts=Object.fromEntries(Object.entries(headings).map(([k,v])=>[k,words(section(text,v))]));
assert.deepEqual(counts,meta.section_words);
assert.equal(Object.values(counts).reduce((a,b)=>a+b,0),meta.core_words);
assert.ok(counts.Discussion/meta.core_words<=.30);
assert.equal(text.trim().split(/\s+/).length,meta.total_markdown_words);
const fig=section(text,"Figures"),figures=[...fig.matchAll(/^!\[[^\]]+\]\(([^)]+)\)$/gm)];
assert.equal(figures.length,6);
assert.deepEqual([...fig.matchAll(/^\*\*Figure (\d+)\./gm)].map(m=>Number(m[1])),[1,2,3,4,5,6]);
assert.equal([...text.matchAll(/^\*\*Table \d+\./gm)].length,1);
assert.equal(meta.figures+meta.main_tables,7);
for(const [file,t] of [[m,text],[s,sup]]){
 for(const match of t.matchAll(/\]\(([^)\n]+)\)/g)){
  const u=match[1];if(/^(https?:|#|mailto:)/.test(u))continue;
  const target=path.resolve(path.dirname(file),u.split("#")[0]);
  assert.ok(fs.existsSync(target),"missing relative link "+u);
 }
}
const original=fs.readFileSync(path.join(root,"manuscripts/climate_colour/Supporting_Information.md"),"utf8");
const ids=t=>[...t.matchAll(/^## .*?\bS(\d+)\./gm)].map(x=>Number(x[1]));
assert.deepEqual(ids(sup),[8,9,10,11,12,13,14,15,16,17,18,19]);
assert.equal(ids(sup).filter(i=>ids(original).includes(i)).length,0);
for(const match of text.matchAll(/\b(Methods|Results) S(\d+)\b/g)){
 const n=Number(match[2]); if(n>=8)assert.ok(sup.includes("## "+match[1]+" S"+n+"."),"missing SI section "+match[0]);
}
for(const h of ["Acknowledgements","Competing interests","Author contributions","Data availability","References","Supporting Information"])section(text,h);
const run=p=>cp.execFileSync(process.execPath,[p,"--check"],{cwd:root,stdio:"inherit"});
run(path.join(dir,"build_combined_si.cjs"));
const combined=fs.readFileSync(path.join(dir,"Supporting_Information_Combined.md"),"utf8");
assert.equal([...combined.matchAll(/^!\[/gm)].length,5);
for(const doi of ["10.2202/1544-6115.1585","10.1016/j.biocon.2025.111322","10.5061/dryad.612jm64gq","10.2905/JRC.2XJ67GR"])assert.ok(combined.includes(doi),doi);
for(const match of combined.matchAll(/\]\(([^)\n]+)\)/g)){const u=match[1];if(!/^(https?:|#|mailto:)/.test(u))assert.ok(fs.existsSync(path.resolve(dir,u.split("#")[0])),"missing combined SI link "+u);}
run(path.join(dir,"render_geometry_realization.cjs"));
run(path.join(dir,"render_temporal_recurrence.cjs"));
run(path.join(root,"manuscripts/climate_colour_20261201/render_integrated_figures.cjs"));
console.log("FCP_MANUSCRIPT_PREFLIGHT_PASS",JSON.stringify({summary_words:meta.summary_words,core_words:meta.core_words,discussion_fraction:meta.discussion_fraction,figures:6,tables:1,local_links_checked:true,si_ids:ids(sup),note:"Editorial and deterministic figure checks only; no empirical rerun or author approval."}));
