#!/usr/bin/env python3
"""Public independent multi-part reflectance / pigment source intake.
Wenzell et al. (2025), Nature Communications, doi 10.1038/s41467-025-57639-3.
Authenticate public figshare article v1 metadata and advertised file checksums.
Inventory schemas only; no inferred specimen IDs, reflectance units or effect sizes.
"""
import argparse,csv,hashlib,io,json,re,zipfile
from pathlib import Path
from urllib.parse import urlparse
import requests
import openpyxl

SOURCES={"reflectance":28287470,"pigment":28287782}
SOURCE_DATA="https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-025-57639-3/MediaObjects/41467_2025_57639_MOESM7_ESM.xlsx"
CAP=100_000_000
session=requests.Session()
session.headers["User-Agent"]="FCP academic data provenance / public research data"
def fetch(url):
    assert urlparse(url).scheme=="https"
    with session.get(url,timeout=(12,60),stream=True) as r:
        r.raise_for_status()
        b=bytearray()
        for c in r.iter_content(1<<20):
            b.extend(c)
            if len(b)>CAP:raise ValueError("fixed download size cap exceeded")
    return bytes(b)
def sha(b):return hashlib.sha256(b).hexdigest()
def inventory(n,b):
    ext=Path(n).suffix.lower()
    if ext==".zip":
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            members=[i for i in z.infolist() if not i.is_dir()]
            # Inspect only small documented textual/tabular member headers;
            # never extract arbitrary archive paths.
            examples=[]
            for i in members:
                if i.file_size<=3_000_000 and Path(i.filename).suffix.lower() in (".csv",".tsv",".txt",".xlsx",".md") and len(examples)<20:
                    try:examples.append(inventory(i.filename,z.read(i)))
                    except Exception as e:examples.append({"name":i.filename,"error":str(e)[:200]})
            return {"name":n,"kind":"zip","member_count":len(members),
                    "member_names_first60":[x.filename for x in members[:60]],
                    "member_suffix_counts":{k:sum(Path(i.filename).suffix.lower()==k for i in members) for k in sorted({Path(i.filename).suffix.lower() for i in members})},"examples":examples}
    if ext==".xlsx":
        w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
        sheets=[]
        for s in w:
            # Published workbook does not supply worksheet dimensions.
            # Limit inspection to actual occupied cells in a fixed leading window.
            first=[]
            for row_i,r in enumerate(s.iter_rows(min_row=1,max_row=18,max_col=18,values_only=True),1):
                values=[[i+1,str(x)[:100]] for i,x in enumerate(r) if x is not None]
                if values:first.append({"row":row_i,"cells":values})
            sheets.append({"sheet":s.title,"first_rows":first})
        w.close()
        return {"name":n,"kind":"xlsx","sheets":sheets}
    if ext in (".csv",".tsv",".txt",".md",".asc"):
        s=b[:12000].decode("utf-8-sig",errors="replace")
        if "readme" in n.lower():
            return {"name":n,"kind":"readme","excerpt":s[:6500]}
        return {"name":n,"kind":"table_or_text","first_lines":[x[:800] for x in s.splitlines()[:5]]}
    return {"name":n,"kind":"unparsed","bytes":len(b)}
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    records={}
    for key,i in SOURCES.items():
        rec={"article_id":i,"expected_doi":f"10.6084/m9.figshare.{i}.v1","files":[]}
        records[key]=rec
        try:
            url=f"https://api.figshare.com/v2/articles/{i}/versions/1"
            meta=json.loads(fetch(url))
            assert int(meta["id"])==i and int(meta["version"])==1
            assert str(meta["doi"]).lower()==rec["expected_doi"]
            authors=[x.get("full_name") for x in meta.get("authors",[])]
            assert any("wenzell" in str(x).lower() or "byers" in str(x).lower() or "neequaye" in str(x).lower() for x in authors)
            rec.update(title=meta["title"],authors=authors,license=meta.get("license"),description=str(meta.get("description",""))[:3500])
            dest=a.out/key;dest.mkdir(exist_ok=True)
            (dest/"metadata.json").write_text(json.dumps(meta,indent=2)+"\n")
            for f in meta["files"]:
                n=Path(f["name"]).name
                assert n==f["name"] and n not in ("","metadata.json")
                u=f.get("downloadUrl") or f.get("download_url")
                v={"name":n,"size_advertised":f.get("size"),"download_url":u,"file_id":f.get("id"),"metadata_keys":sorted(f)}
                rec["files"].append(v)
                try:
                    if f.get("size",0)>CAP:raise ValueError("advertised size above fixed cap")
                    assert u, "no advertised public download URL"
                    b=fetch(u)
                    if f.get("size") is not None:assert len(b)==f["size"]
                    md5=f.get("computed_md5") or f.get("supplied_md5")
                    if md5:assert hashlib.md5(b).hexdigest()==md5
                    (dest/n).write_bytes(b)
                    v.update(status="acquired",bytes=len(b),sha256=sha(b),advertised_md5=md5)
                    try:v["schema"]=inventory(n,b)
                    except Exception as e:v["schema_error"]=str(e)[:300]
                except Exception as e:v.update(status="blocked",error=str(e)[:300])
            rec["status"]="acquired" if rec["files"] and all(f["status"]=="acquired" for f in rec["files"]) else "partial_or_blocked"
        except Exception as e:rec.update(status="blocked",error=str(e)[:300])
    rec={"url":SOURCE_DATA}
    records["publisher_source_data"]=rec
    try:
        b=fetch(SOURCE_DATA)
        with zipfile.ZipFile(io.BytesIO(b)) as z:assert "xl/workbook.xml" in z.namelist()
        dst=a.out/"41467_2025_57639_MOESM7_ESM.xlsx";dst.write_bytes(b)
        rec.update(status="acquired",bytes=len(b),sha256=sha(b),schema=inventory(dst.name,b))
    except Exception as e:rec.update(status="blocked",error=str(e)[:300])
    j={"paper_doi":"10.1038/s41467-025-57639-3","sources":records,
       "scope":"External paired-organ spectral and pigment data acquisition and schema inventory only. Neither field geography nor FCP calibration is measured by this workflow; a successful job need not mean every source was acquired."}
    (a.out/"intake.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_ORGAN_MECHANISM_INTAKE_COMPLETE",json.dumps(j,allow_nan=False),flush=True)
if __name__=="__main__":main()
