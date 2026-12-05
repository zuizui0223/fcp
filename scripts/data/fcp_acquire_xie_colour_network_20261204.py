#!/usr/bin/env python3
"""Acquire the original Xie et al. 2025 data; verify repository identity and inspect schemas."""
import argparse,hashlib,io,json,zipfile
from pathlib import Path
from urllib.parse import quote,urljoin,urlparse
import requests,openpyxl

DOI="10.5061/dryad.612jm64gq"
PAPER="10.1016/j.biocon.2025.111322"
EXPECTED={"bee_visitation_frequency_to_each_floral_color_within_each_island.xlsx",
          "flower_color_reflectance_spectra.xlsx","plant_bee_interactions_on_islands.zip","README.md"}
DRYAD="https://datadryad.org"
ZENODO="https://zenodo.org"
MAX_BYTES=20_000_000
s=requests.Session()
s.headers["User-Agent"]="FCP academic reproducibility source intake"
def get(u,params=None):
    assert urlparse(u).scheme=="https"
    with s.get(u,params=params,timeout=(15,45),stream=True) as r:
        r.raise_for_status()
        b=bytearray()
        for chunk in r.iter_content(65536):
            b.extend(chunk)
            assert len(b)<=MAX_BYTES,"fixed intake size cap"
    return bytes(b)
def api(u,params=None):return json.loads(get(u,params))
def title_ok(x):
    x=str(x).lower()
    return "declining floral color diversity" in x and "bee color preferences in fragmented habitats" in x
def authenticate(b,x,dryad):
    c=x.get("digest") if dryad else x.get("checksum")
    typ=x.get("digestType") if dryad else None
    n=x.get("size")
    assert n is not None and len(b)==int(n),"advertised size mismatch"
    assert c,"no published checksum"
    if ":" in c:alg,val=c.split(":",1)
    else:alg,val=typ or ("sha256" if len(c)==64 else "md5"),c
    alg=alg.lower().replace("-","")
    assert alg in ("md5","sha1","sha256","sha512")
    assert hashlib.new(alg,b).hexdigest().lower()==val.lower(),"published checksum mismatch"
    return {"bytes":len(b),"sha256":hashlib.sha256(b).hexdigest(),"published_checksum":c,"algorithm":alg}
def collect(fs,base,dryad):
    found={}
    for x in fs:
        n=Path(x.get("path","") if dryad else x.get("key","")).name
        if n in EXPECTED:
            assert n not in found,"duplicate expected filename"
            found[n]=x
    assert set(found)==EXPECTED,("unexpected file inventory",sorted(found))
    out={};ledger=[]
    for n,x in sorted(found.items()):
        u=x.get("_links",{}).get("stash:download",{}).get("href") if dryad else (x.get("links",{}).get("self") or x.get("links",{}).get("download"))
        assert u,"no repository-advertised download URL"
        u=urljoin(base,u)
        b=get(u);r=authenticate(b,x,dryad)
        r.update(name=n,file_id=x.get("id"),url=u)
        ledger.append(r);out[n]=b
    return ledger,out
def dryad():
    u=DRYAD+"/api/v2/datasets/"+quote("doi:"+DOI,safe="")
    d=api(u)
    assert str(d.get("identifier","")).lower()=="doi:"+DOI or str(d.get("doi","")).lower()==DOI
    assert title_ok(d.get("title"))
    vu=urljoin(DRYAD,d["_links"]["stash:version"]["href"])
    v=api(vu)
    listing=api(u+"/versions",{"per_page":100})
    versions=listing.get("_embedded",{}).get("stash:versions",[])
    published=[x for x in versions if str(x.get("publicationDate","")).startswith("2025-11-07")]
    if len(published)==1:
        vu=urljoin(DRYAD,published[0].get("_links",{}).get("self",{}).get("href") or "/api/v2/versions/"+str(published[0]["id"]))
        v=api(vu);mode="published_date_2025-11-07"
    else:mode="current_public_version_exact_expected_file_set"
    fu=urljoin(DRYAD,v.get("_links",{}).get("stash:files",{}).get("href") or vu.rstrip("/")+"/files")
    fs=api(fu,{"per_page":100}).get("_embedded",{}).get("stash:files",[])
    print("FCP_XIE_DRYAD_METADATA",json.dumps({"version":v.get("versionNumber"),"mode":mode,"version_url":vu,"files":[{"path":x.get("path"),"size":x.get("size"),"digest":x.get("digest")} for x in fs]}),flush=True)
    ledger,b=collect(fs,DRYAD,True)
    return {"provider":"Dryad","doi":DOI,"version":v.get("versionNumber"),"version_url":vu,"selection":mode,"files":ledger},b
def zenodo():
    hits=api(ZENODO+"/api/records",{"q":'"'+DOI+'"',"size":25}).get("hits",{}).get("hits",[])
    candidates=[h for h in hits if title_ok(h.get("metadata",{}).get("title")) and DOI in json.dumps(h).lower()]
    assert len(candidates)==1,("exact-title DOI-linked mirror count",len(candidates))
    h=candidates[0]
    ledger,b=collect(h.get("files",[]),ZENODO,False)
    return {"provider":"Zenodo explicitly DOI-linked public mirror","doi":DOI,"record_id":h["id"],"version":h.get("metadata",{}).get("version"),"files":ledger},b

# Published v4 member identity, recovered from Dryad metadata in run 47331475382.
V4={
    "bee_visitation_frequency_to_each_floral_color_within_each_island.xlsx":(11677,"df10807d357feae189a6041567748f21cee17109c6e3f4988f82c0ee247a2bf5"),
    "flower_color_reflectance_spectra.xlsx":(554537,"a00d5560daefb47d04c354955cefce55b128da0a76013a6b875979860ef2073d"),
    "plant_bee_interactions_on_islands.zip":(286903,"6acbd86793ff7f6f3e53ff8894604f39342f27c12cecc2f767f277244838a393"),
    "README.md":(3733,"6e2c8fdf105ebb9c9b73dc3d239ccee4911ecf8a09b016fa6d62dbb5911c051a")
}

def verified_v4(data):
    assert set(data)==set(V4)
    ledger=[]
    for name,(n,digest) in sorted(V4.items()):
        b=data[name]
        assert len(b)==n and hashlib.sha256(b).hexdigest()==digest,("v4 identity mismatch",name)
        ledger.append({"name":name,"bytes":n,"sha256":digest,"published_checksum":digest,"algorithm":"sha256"})
    return ledger

def unpack_public_archive(b,provider,url=None):
    data={}
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        members=[x for x in z.infolist() if not x.is_dir() and not x.filename.startswith("__MACOSX/")]
        assert sum(x.file_size for x in members)<=MAX_BYTES
        for x in members:
            name=Path(x.filename).name
            if name in V4:
                assert name not in data,("duplicate data member",name)
                assert x.file_size==V4[name][0]
                data[name]=z.read(x)
    ledger=verified_v4(data)
    return {"provider":provider,"doi":DOI,"version":4,"version_id":406487,"url":url,
            "archive_sha256":hashlib.sha256(b).hexdigest(),"files":ledger},data

def dryad_full_archive():
    # This is the documented Dryad full-dataset download endpoint, not an
    # alternative storage backend or a bypass of login/access controls.
    u=DRYAD+"/api/v2/datasets/"+quote("doi:"+DOI,safe="")
    d=api(u)
    assert str(d.get("identifier","")).lower()=="doi:"+DOI or str(d.get("doi","")).lower()==DOI
    assert title_ok(d.get("title"))
    v=api(urljoin(DRYAD,d["_links"]["stash:version"]["href"]))
    assert str(v.get("versionNumber"))=="4","latest version changed; do not substitute"
    link=d.get("_links",{}).get("stash:download",{}).get("href")
    url=urljoin(DRYAD,link) if link else u+"/download"
    assert urlparse(url).hostname=="datadryad.org"
    return unpack_public_archive(get(url),"Dryad documented public full-archive API",url)

def sheets(b):
    w=openpyxl.load_workbook(io.BytesIO(b),read_only=True,data_only=True)
    out=[]
    for sheet in w:
        header=next(sheet.iter_rows(min_row=1,max_row=1,values_only=True),())
        out.append({"sheet":sheet.title,"rows_including_header":sheet.max_row,"columns":sheet.max_column,
                    "header":[str(v) if v is not None else None for v in header]})
    w.close()
    return out
def inspect(data):
    res=[]
    for name,b in sorted(data.items()):
        if name.endswith(".xlsx"):
            res.append({"file":name,"sheets":sheets(b)})
        elif name.endswith(".zip"):
            with zipfile.ZipFile(io.BytesIO(b)) as z:
                files=[x for x in z.infolist() if not x.is_dir() and not x.filename.startswith("__MACOSX/")]
                assert sum(x.file_size for x in files)<MAX_BYTES
                books=[x for x in files if x.filename.lower().endswith(".xlsx") and not Path(x.filename).name.startswith("~$")]
                res.append({"file":name,"members":[{"name":x.filename,"bytes":x.file_size,"crc32":x.CRC} for x in files],
                    "workbooks":[{"name":x.filename,"sheets":sheets(z.read(x))} for x in books]})
        else:
            res.append({"file":name,"text":b.decode("utf-8-sig",errors="replace")[:20000]})
    return res
def main():
    p=argparse.ArgumentParser();p.add_argument("--out",type=Path,required=True);p.add_argument("--archive",type=Path);a=p.parse_args()
    a.out.mkdir(parents=True,exist_ok=True)
    attempts=[];metadata=None;data={}
    for route in ((lambda: unpack_public_archive(a.archive.read_bytes(),"user-provided archive verified against published Dryad v4 digests")) if a.archive else dryad_full_archive,):
        try:metadata,data=route();break
        except Exception as e:
            r={"route":route.__name__,"error_type":type(e).__name__,"message":str(e)[:1000]}
            attempts.append(r);print("FCP_XIE_SOURCE_ATTEMPT",json.dumps(r),flush=True)
    result={"dataset_doi":DOI,"paper_doi":PAPER,"attempts":attempts,"repository":metadata,
            "acquired_files":len(data),"status":"blocked_source_download",
            "scope":"Authenticated source intake and schema only; no fitted ecological effect or availability inference."}
    if data:
        verified_v4(data)
        d=a.out/"source";d.mkdir(exist_ok=True)
        for n,b in data.items():(d/n).write_bytes(b)
        result["schemas"]=inspect(data)
        result["status"]="authenticated_source_schema_acquired"
    (a.out/"intake.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    # Log a compact receipt and actual network workbook headers. Full schema in artifact.
    print("FCP_XIE_COLOUR_NETWORK_INTAKE_COMPLETE",json.dumps({k:v for k,v in result.items() if k!="schemas"},allow_nan=False),flush=True)
    if data:
        print("FCP_XIE_SCHEMA",json.dumps(result["schemas"],allow_nan=False)[:40000],flush=True)
if __name__=="__main__":main()
