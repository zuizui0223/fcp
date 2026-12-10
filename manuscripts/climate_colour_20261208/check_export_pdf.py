#!/usr/bin/env python3
"""Check exported PDFs structurally, not a substitute for visual inspection."""
import json, sys, re
from pathlib import Path
import fitz

root=Path(sys.argv[1])
out={}
for f in sorted(root.glob("*.pdf")):
    doc=fitz.open(f)
    stats=[]
    for i,p in enumerate(doc,1):
        # The footer is centered near the bottom of the A4 page; any
        # duplicate line-number at the left is a distinct text block.
        footer=[b[4].strip() for b in p.get_text("blocks") if b[1]>p.rect.height-70 and b[4].strip()]
        assert footer==[str(i)],(f.name,i,footer)
        txt=p.get_text()
        assert "\ufffd" not in txt,(f.name,i,"replacement glyph")
        assert len(txt.strip())>100 or p.get_image_info(),(f.name,i,"blank page")
        stats.append({"page":i,"images":len(p.get_image_info()),"footer":footer[0]})
    if f.name=="FCP_December_Manuscript.pdf":
        assert sum(x["images"] for x in stats)==5
        text="".join(p.get_text() for p in doc)
        assert "Spatiotemporal recurrence" in text and "1,332" in text
    elif f.name=="FCP_Combined_Supporting_Information.pdf":
        assert sum(x["images"] for x in stats)==5
        text="".join(p.get_text() for p in doc)
        assert "Results S15." in text and "10.2202/1544-6115.1585" in text and "10.5061/dryad.612jm64gq" in text
    out[f.name]={"pages":len(doc),"page_checks":stats}
assert len(out)==2
(root/"pdf_layout_structural_qa.json").write_text(json.dumps(out,indent=2)+"\n")
print("FCP_DECEMBER_PDF_LAYOUT_STRUCTURAL_QA_PASS",json.dumps({k:v["pages"] for k,v in out.items()}))
