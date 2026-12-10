#!/usr/bin/env python3
"""Export the December manuscript only; preserve author placeholders and original source figures."""
import hashlib,json,re,shutil,subprocess,sys,zipfile
from pathlib import Path
from tempfile import TemporaryDirectory
import cairosvg
from PIL import Image
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

HERE=Path(__file__).resolve().parent
ROOT=HERE.parents[1]
OUT=Path(sys.argv[1]).resolve();OUT.mkdir(parents=True,exist_ok=True)
HEAD=subprocess.check_output(["git","rev-parse","HEAD"],cwd=ROOT,text=True).strip()
SOURCES=[
(ROOT/"manuscripts/FCP_INTEGRATED_GEOGRAPHIC_STRUCTURE_AND_CLIMATE_TRANSFER_20261201.md","FCP_December_Manuscript",6),
(HERE/"Supporting_Information_Combined.md","FCP_Combined_Supporting_Information",5)]
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def field(p,name):
    r=OxmlElement("w:r");b=OxmlElement("w:fldSimple");b.set(qn("w:instr"),name);b.append(r);p._p.append(b)
def suppress_line_numbers(pr):
    el=OxmlElement("w:suppressLineNumbers")
    if pr.find(qn("w:suppressLineNumbers")) is None:
        pr.insert_element_before(el,"w:pBdr","w:shd","w:tabs","w:spacing","w:ind","w:jc","w:rPr","w:sectPr")

def font(style,size):
    style.font.name="Times New Roman";style.font.size=Pt(size)
    style.font.color.rgb=RGBColor.from_string("000000")
def render(src,name,count):
    original=src.read_text(encoding="utf8");main=name=="FCP_December_Manuscript"
    body=original
    if main:
        assert "Recurring axes" in body and "1,332" in body
        body=re.sub(r"^\*\*(?:Working manuscript|Main-text display items|Draft section word counts)[^\n]*\n\n","",body,flags=re.M)
    elif name=="FCP_Original_Supporting_Information":
        body=body.replace("# Supporting Information\n","# Supporting Information — original analyses\n\nOriginal figure numbering is retained in this archived supplement. In the December main paper, the original measurement figure is Figure 5. Read together with the December supplement.\n",1)
    if name=="FCP_Original_Supporting_Information":
        body=body.replace("Figure 3 uses four purposefully selected photographs","Figure 5 of the December main paper uses four purposefully selected photographs",1)
    with TemporaryDirectory() as tmpname:
        tmp=Path(tmpname);image_files=[]
        def picture(m):
            alt,rel=m.groups();source=(src.parent/rel).resolve()
            assert source.is_file(),source
            if source.suffix.lower()==".svg":
                p=tmp/(source.stem+".png")
                cairosvg.svg2png(url=str(source),write_to=str(p),output_width=2400)
            else:p=source
            with Image.open(p) as im:w,h=im.size
            width=min(6.2,5.9*w/h) if main else min(6.2,6.0*w/h)
            image_files.append({"source":str(source.relative_to(ROOT)),"sha256":digest(source),"pixels":[w,h]})
            return f"![{alt}]({p.as_posix()}){{width={width:.3f}in}}"
        body=re.sub(r"!\[([^\]]*)\]\(([^)]+)\)",picture,body)
        assert len(image_files)==count,(name,len(image_files),count)
        def link(m):
            label,url=m.groups()
            if url.startswith(("https:","http:","mailto:","#")):return m.group(0)
            base,sep,anchor=url.partition("#");p=(src.parent/base).resolve()
            if not p.exists():return m.group(0)
            rel=p.relative_to(ROOT).as_posix()
            return f"[{label}](https://github.com/zuizui0223/fcp/blob/{HEAD}/{rel}{sep}{anchor})"
        body=re.sub(r"(?<!!)\[([^\]\n]+)\]\(([^)\n]+)\)",link,body)
        md=tmp/"input.md";md.write_text(body,encoding="utf8")
        dest=OUT/(name+".docx")
        subprocess.run(["pandoc",str(md),"-f","markdown-implicit_figures","-o",str(dest)],check=True)
        doc=Document(dest);doc.core_properties.title=original.splitlines()[0].lstrip("# ")
        doc.core_properties.author="";doc.core_properties.last_modified_by=""
        for style in doc.styles:
            if style.type in (1,2):
                size=12
                if style.name=="Title":size=16
                elif style.name.startswith("Heading"):size=14 if style.name=="Heading 1" else 12
                font(style,size)
        normal=doc.styles["Normal"];normal.paragraph_format.line_spacing=1.5
        normal.paragraph_format.space_after=Pt(6)
        for sect in doc.sections:
            sect.page_width=Inches(8.27);sect.page_height=Inches(11.69)
            sect.top_margin=sect.bottom_margin=Inches(.85)
            sect.left_margin=Inches(1.0);sect.right_margin=Inches(.9)
            sect.footer_distance=Inches(.45)
            p=sect.footer.paragraphs[0];p.alignment=WD_ALIGN_PARAGRAPH.CENTER;field(p,"PAGE")
            # LibreOffice applies the section's line-numbering to footer text
            # unless suppressed explicitly, yielding an extra number at the left.
            suppress_line_numbers(p._p.get_or_add_pPr())
            if main:
                ln=OxmlElement("w:lnNumType");ln.set(qn("w:countBy"),"1");ln.set(qn("w:start"),"1");ln.set(qn("w:restart"),"continuous")
                old=sect._sectPr.find(qn("w:lnNumType"))
                if old is not None:sect._sectPr.remove(old)
                sect._sectPr.insert_element_before(ln,"w:pgNumType","w:cols","w:formProt","w:vAlign","w:noEndnote","w:titlePg","w:textDirection","w:bidi","w:rtlGutter","w:docGrid")
        for style in doc.styles:
            if style.name in ("Header","Footer"):
                suppress_line_numbers(style._element.get_or_add_pPr())
        first_main_figure=True
        for p in doc.paragraphs:
            p.paragraph_format.line_spacing=1.5
            if main and p.text.strip()=="Figures":
                # Start the figure section on a fresh page and keep its
                # heading with the first image rather than creating a
                # heading-only page before an explicit image page break.
                p.paragraph_format.page_break_before=True
                p.paragraph_format.keep_with_next=True
            if p._p.xpath(".//w:drawing"):
                p.alignment=WD_ALIGN_PARAGRAPH.CENTER
                p.paragraph_format.page_break_before=main and not first_main_figure
                if main:first_main_figure=False
                p.paragraph_format.keep_with_next=True
            if p.text.startswith(("Figure ","Figure S")):
                p.paragraph_format.keep_together=True
            # Keep genuine table captions next to their table, not with an
            # unrelated prose paragraph which merely begins "Table S".
            nxt=p._p.getnext()
            if nxt is not None and nxt.tag==qn("w:tbl") and re.match(r"^Table (?:S)?\d+\.",p.text):
                p.paragraph_format.keep_with_next=True
                p.paragraph_format.keep_together=True
        for table in doc.tables:
            nc=len(table.columns)
            if nc==3:weights=[.48,.26,.26]
            elif nc==7:weights=[.13,.08,.13,.165,.165,.165,.165]
            elif nc==6:weights=[.08,.32,.25,.12,.115,.115]
            else:weights=[1/nc]*nc
            table.autofit=False
            for col,f in zip(table.columns,weights):
                col.width=Inches(6.28*f)
                for cell in col.cells:cell.width=col.width
            for i,row in enumerate(table.rows):
                pr=row._tr.get_or_add_trPr();pr.append(OxmlElement("w:cantSplit"))
                if i==0:pr.append(OxmlElement("w:tblHeader"))
                for cell in row.cells:
                    for p in cell.paragraphs:
                        p.paragraph_format.line_spacing=1.15
                        p.paragraph_format.space_after=Pt(3)
                        for run in p.runs:run.font.name="Times New Roman";run.font.size=Pt(9 if nc>=5 else 11)
        doc.save(dest)
        reopened=Document(dest);assert len(reopened.inline_shapes)==count
        xml=zipfile.ZipFile(dest).read("word/document.xml").decode()
        if main:
            assert "Recurring axes" in xml and "1,332" in xml and "174 words" not in xml
            assert "w:lnNumType" in xml and 'w:restart="continuous"' in xml
            with zipfile.ZipFile(dest) as z:
                assert "w:suppressLineNumbers" in z.read("word/footer1.xml").decode()
                assert z.read("word/footer1.xml").decode().count('w:instr="PAGE"')==1
            assert all(f"Figure {i}." in xml for i in range(1,7))
            assert len(reopened.tables)==1
        return {"source":str(src.relative_to(ROOT)),"source_sha256":digest(src),"docx":dest.name,
                "docx_sha256":digest(dest),"figures":image_files,"tables":len(reopened.tables)}
records=[render(*x) for x in SOURCES]
# Preserve all original companion tables and the three exact December receipts.
for p in sorted((ROOT/"manuscripts/climate_colour").glob("Table_S*")):
    if p.is_file():shutil.copyfile(p,OUT/p.name)
shutil.copyfile(HERE/"reviewer_evidence_manifest.json",OUT/"reviewer_evidence_manifest.json")
for source in ["results/polymorphism_h2_third_cohort_prospective_white_axis_20260917/result.json","results/fcp_original_447500_five_cohort_verified_reporting_20261018.json","results/fcp_axis_realization_recurrence_verified_20261210.json","results/fcp_axis_representation_bridge_verified_20261210.json","results/fcp_historical_axis_realization_verified_20261211.json","results/fcp_distance_recurrence_verified_20261211.json"]:
    target=OUT/"Geometry_receipts"/source
    target.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(ROOT/source,target)
for filename in ["fcp_geographic_colour_persistence_verified_20261206.json","fcp_persistent_colour_climate_components_verified_20261207.json","fcp_persistence_geographic_leverage_verified_20261208.json"]:
    shutil.copyfile(ROOT/"results"/filename,OUT/filename)
figdir=OUT/"Main_Figures";figdir.mkdir(exist_ok=True)
for n,r in enumerate(records[0]["figures"],1):
    p=ROOT/r["source"];shutil.copyfile(p,figdir/(f"Figure_{n}"+p.suffix))
(OUT/"export_manifest.json").write_text(json.dumps({"source_commit":HEAD,"documents":records,"status":"review_draft_author_fields_unconfirmed"},indent=2)+"\n")
print("FCP_DECEMBER_DOCX_EXPORT_PASS",json.dumps({"source_commit":HEAD,"documents":[{"file":x["docx"],"figures":len(x["figures"]),"tables":x["tables"]} for x in records]}))
