#!/usr/bin/env python3
"""Acquire the original Sullivan & Koski 2021 dataset and inspect its schema.

This is an intake stage, not a phenotype or climate-association result.
The expected workbook and R script are named in Dryad's public dataset
record. Validate DOI/version metadata, file identity and source checksums
where published; archive the bytes with locally computed SHA256.
"""
import argparse, hashlib, io, json, re, zipfile
from pathlib import Path
from urllib.parse import quote, urljoin, urlparse
import requests
import openpyxl

DOI="10.5061/dryad.7wm37pvrq"
TITLE="The effects of climate change on floral anthocyanin polymorphisms"
EXPECTED=("Flower_Anthocyanin_Climate_Change_code_data.xlsx","Final_Herbarium_Code.R")
DRYAD="https://datadryad.org"
ZENODO="https://zenodo.org"
MIRROR_ID=4533328
ATTEMPTS=[]
SESSION=requests.Session()
SESSION.headers.update({"User-Agent":"FCP-reproducibility/1.0 (public research data intake)"})

def fetch(url):
    r=SESSION.get(url,timeout=(12,35),allow_redirects=True)
    r.raise_for_status()
    if len(r.content)>20_000_000:raise ValueError("unexpected file size")
    return r

def api(url):
    return fetch(url).json()

def fail(where,err):
    ATTEMPTS.append({"route":where,"error_type":type(err).__name__,
                     "message":str(err)[:250]})

def check_file(name,b,checksum=None):
    if name.endswith(".xlsx"):
        assert b[:4]==b"PK\x03\x04", "not an XLSX file"
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            assert "xl/workbook.xml" in z.namelist()
    else:
        s=b.decode("utf-8-sig")
        assert len(s)>100 and "<html" not in s[:500].lower()
    if checksum:
        if ":" in checksum:
            alg,val=checksum.split(":",1)
        else:
            alg,val=("sha256" if len(checksum)==64 else "md5"),checksum
        if alg.lower() in ("md5","sha1","sha256"):
            assert hashlib.new(alg.lower(),b).hexdigest().lower()==val.lower(), "published checksum mismatch"
        else:raise ValueError("unknown published checksum type")
    return {"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),
            "published_checksum":checksum}

def dryad():
    root=api(DRYAD+"/api/v2/datasets/"+quote("doi:"+DOI,safe=""))
    assert str(root.get("identifier","")).lower()=="doi:"+DOI or str(root.get("doi","")).lower()==DOI
    assert TITLE.lower() in str(root.get("title","")).lower()
    version_link=root["_links"]["stash:version"]["href"]
    version_url=urljoin(DRYAD,version_link)
    v=api(version_url)
    # Dataset has a single public 2021-02-10 version according to record.
    ver=v.get("versionNumber")
    if ver is not None:assert int(ver)==1,"version drift"
    files_link=v.get("_links",{}).get("stash:files",{}).get("href")
    if not files_link:files_link=version_url.rstrip("/")+"/files"
    fl=api(urljoin(DRYAD,files_link))
    fs=fl.get("_embedded",{}).get("stash:files",[])
    by={Path(x.get("path","")).name:x for x in fs}
    files={};meta={}
    for n in EXPECTED:
        x=by[n]
        url=x.get("_links",{}).get("stash:download",{}).get("href")
        if not url:
            raise ValueError("no public file download link in API")
        b=fetch(urljoin(DRYAD,url)).content
        checksum=x.get("digest")
        if checksum and x.get("digestType"):checksum=x["digestType"].lower().replace("-","")+":"+checksum
        meta[n]=dict(check_file(n,b,checksum),file_id=x.get("id"),public_download=urljoin(DRYAD,url))
        files[n]=b
    return files,{"provider":"Dryad","dataset_identifier":root.get("identifier"),"version_number":ver,"version_api":version_url,"files":meta}

def zenodo():
    u=f"{ZENODO}/api/records/{MIRROR_ID}"
    r=api(u)
    m=r["metadata"]
    assert int(r["id"])==MIRROR_ID
    assert TITLE.lower() in str(m["title"]).lower()
    # Clemson's official repository identifies this record as the mirror.
    assert DOI.lower() in json.dumps(r).lower(),"Dryad DOI missing from mirror metadata"
    by={x["key"]:x for x in r["files"]}
    files={};meta={}
    for n in EXPECTED:
        x=by[n]
        url=x["links"].get("self") or x["links"].get("download")
        b=fetch(url).content
        meta[n]=dict(check_file(n,b,x.get("checksum")),public_download=url)
        files[n]=b
    return files,{"provider":"Zenodo mirror identified by Clemson University","record_id":MIRROR_ID,"record_api":u,"files":meta}

def inventory(b):
    w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    info=[]
    for s in w:
        candidates=[]
        for i,row in enumerate(s.iter_rows(min_row=1,max_row=min(6,s.max_row or 1),values_only=True),1):
            names=[str(x).strip() for x in row if isinstance(x,str) and x.strip()]
            # Print column headings only. No raw occurrence locations or
            # specimen metadata are printed to Actions logs.
            if i==1:
                candidates=[str(x).strip() if isinstance(x,str) else ("<numeric>" if x is not None else "") for x in row]
                break
        info.append({"sheet":s.title,"max_row":s.max_row,"max_column":s.max_column,
                     "first_row_schema":candidates})
    w.close()
    return info

def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    result={"doi":DOI,"expected_files":EXPECTED,"attempts":ATTEMPTS,"scope":"Source intake and schema inventory only. No row-level comparator result."}
    for method in (dryad,zenodo):
        try:
            files,source=method()
            result["source"]=source
            result["workbook_sheets"]=inventory(files[EXPECTED[0]])
            # R source is retained in archive for exact outcome and
            # variable mapping; log relevant import/model code, not records.
            rc=files[EXPECTED[1]].decode("utf-8-sig")
            result["code_schema_lines"]=[s[:400] for s in rc.splitlines()
                if re.search(r"read[._]|read_excel|sheet\s*=|glm\(|logistf\(|formula|scale\(|colnames|names\(",s,re.I)][:50]
            for n,b in files.items():(a.out/n).write_bytes(b)
            result["status"]="acquired"
            break
        except Exception as e:fail(method.__name__,e)
    else:result["status"]="blocked_source_download"
    (a.out/"intake.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FCP_HERBARIUM_INTAKE_COMPLETE",json.dumps(result,allow_nan=False),flush=True)
    # A blocked intake is explicit in the receipt and artifact. Do not
    # imply that an incomplete acquisition is an empirical test.
if __name__=="__main__":main()
