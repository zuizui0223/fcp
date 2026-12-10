#!/usr/bin/env node
const fs=require("node:fs"),path=require("node:path");
function combine(original,december,refs){
 const old=original.replace(/^# Supporting Information\n\n\*\*[^\n]+\*\*\n\n/,"")
  .replace("Figure 3 uses four purposefully selected photographs","Figure 5 of the December main paper uses four purposefully selected photographs")
  .replace("Figures 1–3 and S3–S4 can be rebuilt","The original October Figures 1–3 and S3–S4 can be rebuilt")
  .replace(/\]\(([^)\n]+)\)/g,(all,p)=>/^(https?:|mailto:|#|\.\.\/)/.test(p)?all:"]("+ "../climate_colour/"+p+")");
 if(old.startsWith("# Supporting Information"))throw Error("historical title strip");
 let newer=december.replace(/^# Supporting Information — December extension\n\n\*\*[^\n]+\*\*\n\n/,"");
 if(newer.startsWith("# Supporting Information"))throw Error("December title strip");
 return "# Supporting Information\n\n**Spatiotemporal recurrence of within-species photographic flower colour and the limits of climatic prediction**\n\nThis combined review supplement preserves the original analyses and the December extensions. Original figure and table numbers are retained; the main measurement figure is now Figure 5. Methods and results retain their archived S identifiers. The source documents remain unchanged except for explicit citation and reference-label corrections in the December extension. References shared with the main paper are listed there; the additional SI references are listed at the end of this file.\n\n## Original analyses\n\n"+old.trim()+"\n\n## December extensions\n\n"+newer.trim()+"\n\n"+refs.trim()+"\n";
}
const dir=__dirname;const text=combine(fs.readFileSync(path.join(dir,"../climate_colour/Supporting_Information.md"),"utf8"),fs.readFileSync(path.join(dir,"Supporting_Information_December.md"),"utf8"),"## Additional SI references\n\nPhipson B, Smyth GK. 2010. Permutation P-values should never be zero: calculating exact P-values when permutations are randomly drawn. *Statistical Applications in Genetics and Molecular Biology* **9**: Article 39. https://doi.org/10.2202/1544-6115.1585\n\nXie H, Ren P, Zhu C, Liu J, Sun M, Si X, Ding P. 2025. Declining floral color diversity alters bee color preferences in fragmented habitats. *Biological Conservation* **309**: 111322. https://doi.org/10.1016/j.biocon.2025.111322\n\nXie H, Ren P, Zhu C, Liu J, Sun M. 2025. Data: Declining floral color diversity shifts bee color preferences in fragmented habitats. Dryad, version published 7 November 2025 (version 4). https://doi.org/10.5061/dryad.612jm64gq (metadata only; files not acquired).\n");
const target=path.join(dir,"Supporting_Information_Combined.md");
if(process.argv.includes("--check")){if(fs.readFileSync(target,"utf8")!==text)throw Error("Combined SI differs from archived sources");console.log("FCP_COMBINED_SI_REPLAY_PASS");}else fs.writeFileSync(target,text);
