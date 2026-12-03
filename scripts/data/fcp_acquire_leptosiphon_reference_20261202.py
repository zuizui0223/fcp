#!/usr/bin/env python3
"""Acquire published white/pink reference data and inspect original schemas.

Grossenbacher et al. (AJB 2026), author-cited Dryad version 6. Enumerate
public versions; label any alternative version explicitly. Only official
public download URLs advertised by repositories; do not circumvent access
controls or guess file names. Intake is not a colour or climate result.
"""
import argparse,hashlib,io,json,re,time,zipfile
from pathlib import Path
from urllib.parse import quote,urljoin,urlparse
import requests
import pandas as pd
import openpyxl

DOI="10.5061/dryad.3n5tb2rrp"
TITLE="Soil and climate contribute to maintenance of a flower color polymorphism"
DRYAD="https://datadryad.org"
ZENODO="https://zenodo.org"
MAX_FILE_BYTES=20_000_000
SESSION=requests.Session()
SESSION.headers["User-Agent"]="FCP academic reproducibility / published data intake"
ATTEMPTS=[]
def request(url,params=None):
    r=SESSION.get(url,params=params,timeout=(10,30),stream=True)
    r.raise_for_status()
    b=bytearray()
    try:
        for q in r.iter_content(1<<16):
            b.extend(q)
            if len(b)>MAX_FILE_BYTES:raise ValueError("download exceeds fixed size cap")
        return bytes(b)
    finally:r.close()
def api(url,params=None):return json.loads(request(url,params))
def diagnostic(route,e):
    ATTEMPTS.append({"route":route,"error_type":type(e).__name__,"message":str(e)[:300]})
def identity(title):return TITLE.lower() in str(title).lower()
def check(b,checksum,typ=None):
    if checksum:
        alg,val=(checksum.split(":",1) if ":" in checksum else (typ or ("sha256" if len(checksum)==64 else "md5"),checksum))
        alg=alg.lower().replace("-","")
        assert alg in ("md5","sha1","sha256","sha512")
        assert hashlib.new(alg,b).hexdigest().lower()==val.lower(),"repository checksum mismatch"
    return {"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"published_checksum":checksum,"checksum_type":typ}
def dryad():
    d=api(DRYAD+"/api/v2/datasets/"+quote("doi:"+DOI,safe=""))
    assert str(d.get("identifier","")).lower()=="doi:"+DOI or str(d.get("doi","")).lower()==DOI
    assert identity(d.get("title"))
    # The dataset endpoint returns the latest visible version, not all
    # versions. Enumerate the documented version-list endpoint explicitly.
    # Do not equate a current public version with the article-cited v6.
    latest_url=urljoin(DRYAD,d["_links"]["stash:version"]["href"])
    latest=api(latest_url)
    versions_url=DRYAD+"/api/v2/datasets/"+quote("doi:"+DOI,safe="")+"/versions"
    listing=api(versions_url,{"per_page":100})
    versions=listing.get("_embedded",{}).get("stash:versions",[])
    inventory=[{k:x.get(k) for k in ("id","versionNumber","versionStatus","curationStatus","visibility","publicationDate","lastModificationDate","_links")} for x in versions]
    latest_info={k:latest.get(k) for k in ("id","versionNumber","versionStatus","curationStatus","visibility","publicationDate","lastModificationDate")}
    print("FCP_LEPTOSIPHON_DRYAD_VERSION_INVENTORY",json.dumps({"latest":latest_info,"versions":inventory,"embedded_keys":list(listing.get("_embedded",{}))},allow_nan=False),flush=True)
    matches=[x for x in versions if str(x.get("versionNumber"))=="6"]
    if len(matches)>1:raise ValueError("ambiguous article-cited version")
    if len(matches)==1:
        chosen=matches[0]
        version_url=urljoin(DRYAD,chosen.get("_links",{}).get("self",{}).get("href") or "/api/v2/versions/"+str(chosen["id"]))
        v=api(version_url)
        assert str(v.get("versionNumber"))=="6"
        mode="article_cited_v6"
    elif str(latest.get("versionNumber"))=="6":
        version_url=latest_url;v=latest;mode="article_cited_v6"
    else:
        # Public latest is an independently labelled candidate reference,
        # not a substitute claimed to reproduce the article's version.
        version_url=latest_url;v=latest;mode="current_public_version_not_article_v6"
    file_url=urljoin(DRYAD,v.get("_links",{}).get("stash:files",{}).get("href") or version_url.rstrip("/")+"/files")
    f=api(file_url,{"per_page":100})
    fs=f.get("_embedded",{}).get("stash:files",[])
    assert fs,"empty published file list"
    files=[];available={}
    for x in fs:
        n=Path(x.get("path","")).name
        if not n:continue
        # No speculative download paths: use only API-advertised link.
        u=x.get("_links",{}).get("stash:download",{}).get("href")
        rec={"name":n,"repository_file_id":x.get("id"),"advertised_size":x.get("size"),"download_status":"not_attempted"}
        if not u:
            rec["download_status"]="no_advertised_download"
        else:
            try:
                u=urljoin(DRYAD,u)
                assert urlparse(u).scheme=="https"
                b=request(u);rec.update(check(b,x.get("digest"),x.get("digestType")),download_status="acquired")
                available[n]=b
            except Exception as e:
                rec.update(download_status="blocked",error_type=type(e).__name__,error=str(e)[:220])
        files.append(rec)
    return {"provider":"Dryad","dataset_identifier":d.get("identifier"),"version":v.get("versionNumber"),
            "version_api":version_url,"version_selection":mode,"latest_version_metadata":latest_info,"visible_version_inventory":inventory,"files":files},available
def zenodo():
    # Only accept a public author mirror explicitly identifying the exact
    # Dryad DOI and title. A different dataset/version is not a fallback.
    hits=api(ZENODO+"/api/records",{"q":'"'+DOI+'"',"size":25}).get("hits",{}).get("hits",[])
    found=[]
    for h in hits:
        if identity(h.get("metadata",{}).get("title")) and DOI in json.dumps(h).lower():
            found.append(h)
    if len(found)!=1:raise ValueError(f"exact-title/DOI public mirror candidates: {len(found)}")
    r=found[0];m=r["metadata"]
    version=str(m.get("version","")).strip()
    if version and version not in ("6","v6","V6","6.0"):raise ValueError("mirror version not verified as version 6")
    # If no version is documented, retain provenance but do not assert v6.
    files=[];available={}
    for x in r.get("files",[]):
        n=Path(x["key"]).name;u=x.get("links",{}).get("self") or x.get("links",{}).get("download")
        rec={"name":n,"advertised_size":x.get("size"),"download_status":"not_attempted"}
        try:
            assert u and urlparse(u).scheme=="https"
            b=request(u);rec.update(check(b,x.get("checksum")),download_status="acquired")
            available[n]=b
        except Exception as e:rec.update(download_status="blocked",error_type=type(e).__name__,error=str(e)[:220])
        files.append(rec)
    return {"provider":"Zenodo explicitly linked DOI mirror","record_id":r["id"],"version":version or None,"files":files},available

def schema(name,b):
    ext=Path(name).suffix.lower()
    if ext in (".csv",".tsv",".txt"):
        if ext==".txt":return {"name":name,"kind":"text","bytes":len(b)}
        try:
            d=pd.read_csv(io.BytesIO(b),sep="\t" if ext==".tsv" else ",",low_memory=False)
            # Print only low-cardinality colour/morph categories and schema.
            cols=[]
            for k in d:
                r={"column":str(k),"dtype":str(d[k].dtype),"nonmissing":int(d[k].notna().sum())}
                if re.search(r"colou?r|morph|pink|white|lobe|throat",str(k),re.I):
                    if d[k].nunique(dropna=True)<=12:
                        r["category_counts"]={str(v):int(n) for v,n in d[k].value_counts().items()}
                cols.append(r)
            return {"name":name,"kind":"delimited_table","rows":len(d),"columns":cols}
        except Exception as e:return {"name":name,"kind":"parse_failed","error":str(e)[:200]}
    if ext==".xlsx":
        try:
            w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
            out=[]
            for s in w:
                header=next(s.iter_rows(min_row=1,max_row=1,values_only=True),())
                out.append({"sheet":s.title,"rows_including_header":s.max_row,"columns":[str(x) if x is not None else "" for x in header]})
            w.close()
            return {"name":name,"kind":"xlsx","sheets":out}
        except Exception as e:return {"name":name,"kind":"parse_failed","error":str(e)[:200]}
    if ext==".zip":
        with zipfile.ZipFile(io.BytesIO(b)) as z:
            members=[{"name":x.filename,"size":x.file_size} for x in z.infolist() if not x.is_dir()]
            return {"name":name,"kind":"zip","members":members}
    return {"name":name,"kind":"other","bytes":len(b)}
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    info=[];data={}
    for route in (dryad,zenodo):
        try:
            r,b=route();info.append(r)
            if b:
                data=b
                break
        except Exception as e:diagnostic(route.__name__,e)
    (a.out/"source").mkdir(exist_ok=True)
    schemas=[]
    for n,b in data.items():
        assert Path(n).name==n
        (a.out/"source"/n).write_bytes(b)
        schemas.append(schema(n,b))
    j={"dataset_doi":DOI,"paper_doi":"10.1002/ajb2.70018","article_cited_version":6,
       "repositories":info,"attempts":ATTEMPTS,"acquired_files":len(data),
       "schemas":schemas,"status":"source_bytes_acquired_schema_pending_semantic_mapping" if data else "blocked_source_download",
       "scope":"Public repository source intake only; no inferred observation ID or colour encoding, no external biological result. A checksum is recorded where advertised. Do not conflate a successful workflow receipt with a successful dataset download."}
    (a.out/"intake.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_WHITE_PINK_REFERENCE_INTAKE_COMPLETE",json.dumps(j,allow_nan=False),flush=True)
if __name__=="__main__":main()
