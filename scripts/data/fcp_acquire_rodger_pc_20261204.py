#!/usr/bin/env python3
"""Acquire exact published Rodger et al. 2021 pollinator-contribution table."""
import argparse,hashlib,io,json
from pathlib import Path
import pandas as pd
import requests

SHA="38ffb9b6438e8e0f683c0f1504ff500c59603b641dcf6936e4e29f232bc66e6a"
FILE="S3_pc_publish.csv"
DOI="10.6084/m9.figshare.14607882.v1"
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    r=requests.get("https://api.figshare.com/v2/articles/14607882/versions/1",timeout=(10,45));r.raise_for_status();m=r.json()
    assert m["id"]==14607882 and m["version"]==1 and m["doi"]==DOI
    fs=[f for f in m["files"] if f["name"]==FILE and f["id"]==28041726];assert len(fs)==1
    f=fs[0];url=f.get("download_url") or f.get("downloadUrl")
    assert url and url.startswith("https://")
    r=requests.get(url,timeout=(10,45));r.raise_for_status();b=r.content
    assert len(b)==f["size"] and hashlib.sha256(b).hexdigest()==SHA
    md5=f.get("computed_md5") or f.get("supplied_md5")
    if md5:assert hashlib.md5(b).hexdigest()==md5
    (a.out/FILE).write_bytes(b)
    d=pd.read_csv(io.BytesIO(b),encoding="latin-1",low_memory=False)
    assert len(d)==1528
    cols=[]
    for k in d:
        q=d[k].dropna()
        z={"name":k,"nonmissing":len(q),"unique":int(q.nunique()),"dtype":str(d[k].dtype)}
        if q.nunique()<=25:z["counts"]={str(v):int(n) for v,n in q.value_counts().items()}
        elif pd.api.types.is_numeric_dtype(q):z["range"]=[float(q.min()),float(q.max())]
        cols.append(z)
    j={"paper_doi":"10.1126/sciadv.abd3524","data_doi":DOI,"file":FILE,"file_id":f["id"],"sha256":SHA,"md5":md5,"bytes":len(b),"download_url":url,"license":m.get("license"),"title":m.get("title"),"description":m.get("description"),"rows":len(d),"columns":cols,"other_files":[{"name":x["name"],"id":x["id"],"size":x["size"]} for x in m["files"]],"encoding":"latin-1","scope":"Source intake and schema only; no inferred units or numerical association."}
    (a.out/"intake.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_PC_INTAKE_COMPLETE",json.dumps(j,allow_nan=False),flush=True)
if __name__=="__main__":main()
