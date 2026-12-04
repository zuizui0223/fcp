#!/usr/bin/env python3
"""Acquire the original 42-species UV-pattern herbarium data, not an ozone replication."""
import argparse,hashlib,io,json
from pathlib import Path
import requests
import openpyxl

DOI="10.5061/dryad.ttdz08kw1"
RECORD=4002484
EXPECTED=("Koski_et_al._Current_Biology_Data.xlsx","Koski_et_al._Current_Biology_Dryad.R","bushytree.nex")
def fetch(url):
    r=requests.get(url,timeout=(10,35),headers={"User-Agent":"FCP academic data provenance"})
    r.raise_for_status()
    assert len(r.content)<10_000_000
    return r.content
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    j={"doi":DOI,"mirror_record":RECORD,"paper_doi":"10.1016/j.cub.2020.08.077",
       "erratum_doi":"10.1016/j.cub.2021.05.022","scope":"Public source acquisition and workbook schema only. The published ozone attribution is contested and not reused as established. No spatial or climate result."}
    try:
        r=json.loads(fetch(f"https://zenodo.org/api/records/{RECORD}"))
        assert int(r["id"])==RECORD and DOI in json.dumps(r).lower()
        assert "floral pigmentation has responded rapidly" in r["metadata"]["title"].lower()
        by={x["key"]:x for x in r["files"]}
        assert set(EXPECTED)<=set(by)
        files={}
        for n in EXPECTED:
            f=by[n];u=f["links"].get("self") or f["links"].get("download")
            assert u and u.startswith("https://")
            b=fetch(u)
            assert len(b)==f["size"]
            check=f["checksum"];alg,v=check.split(":",1)
            assert hashlib.new(alg,b).hexdigest()==v
            files[n]={"sha256":hashlib.sha256(b).hexdigest(),"bytes":len(b),"published_checksum":check,"url":u}
            (a.out/n).write_bytes(b)
        j["files"]=files
        w=openpyxl.load_workbook(a.out/EXPECTED[0],read_only=True,data_only=True)
        sheets=[]
        for s in w:
            rows=list(s.iter_rows(min_row=1,max_row=10,max_col=min(s.max_column or 60,60),values_only=True))
            # Metadata and headers only; no specimen records or coordinates.
            # Identify leading nonempty textual header cells, and retain
            # occupied row/column counts. Data dictionary sheet may include
            # field descriptions.
            head=[]
            for i,row in enumerate(rows,1):
                text=[(k+1,str(v)[:180]) for k,v in enumerate(row) if isinstance(v,str) and v.strip()]
                if i<=2 or "metadata" in s.title.lower() or "readme" in s.title.lower():
                    head.append({"row":i,"text":text})
            sheets.append({"sheet":s.title,"max_row":s.max_row,"max_column":s.max_column,"header_text":head})
        w.close()
        j["workbook_sheets"]=sheets
        j["r_code"]=(a.out/EXPECTED[1]).read_text(encoding="utf-8-sig",errors="replace")
        j["status"]="acquired"
    except Exception as e:
        j.update(status="blocked_or_partial",error_type=type(e).__name__,error=str(e)[:350])
    (a.out/"intake.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_UV_PATTERN_INTAKE_COMPLETE",json.dumps(j,allow_nan=False),flush=True)
if __name__=="__main__":main()
