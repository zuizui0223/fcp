#!/usr/bin/env python3
"""Bounded, public-source intake for independent population genetic evidence."""
import argparse, hashlib, io, json, re, zipfile
from pathlib import Path
from urllib.parse import quote, urljoin, urlparse
import numpy as np
import pandas as pd
import requests

PARENT_SHA="3455a0376d598bd1846dcc6574e93255fc0c8b05f8aa06079392cf546f15f400"
SOURCES={
 "gamba_muchhala":{"doi":"10.5061/dryad.d2547d819","files":["Fst_data.csv","Fst_spp.csv","Fst_script.R"],"unit":"study/species-wide differentiation; not geographic pairwise Fst"},
 "yoder":{"doi":"10.5061/dryad.fxpnvx0w3","files":["data.zip","README.text"],"unit":"plant/associate geographic genetic distance matrices; require exact plant names, geographic vertices, marker definitions"}
}
ENCELIA_HEAD="8e62f29101f8836527dd8317637012500af54f8a"
ENCELIA_FILES={"data/black_yellow.cleaned11Sept23.csv":"bb7f191ed5308ad2e82aa6079c198db7a5778a47",
 "data/Encelia_farinosa.qual_filtered20.cov_filtered_min5_max5x.af0.0_miss0.5.vcf.gz":"37082b59930319d3268f22f8078a4b055dde0b37"}
BASE="https://datadryad.org"
S=requests.Session();S.headers["User-Agent"]="FCP research reproducibility source intake (public records)"

def sha(b):return hashlib.sha256(b).hexdigest()
def get(url,log,label,limit=150_000_000):
    try:
        with S.get(url,timeout=(15,50),stream=True) as r:
            v={"label":label,"http_status":r.status_code,"content_type":r.headers.get("Content-Type",""),"final_url":r.url.split("?")[0]}
            log.append(v)
            if r.status_code!=200:return None
            buf=bytearray()
            for x in r.iter_content(1024*1024):
                buf.extend(x)
                if len(buf)>limit:v["status"]="size_limit";return None
            b=bytes(buf);v.update(bytes=len(b),sha256=sha(b))
            return b
    except requests.RequestException as e:
        log.append({"label":label,"status":"request_failed","exception":type(e).__name__})
        return None
def parse_json(b):
    if b is None:return None
    try:return json.loads(b)
    except (json.JSONDecodeError,UnicodeDecodeError):return None
def href(x,k):
    d=x.get("_links",{}).get(k,{})
    return urljoin(BASE,d.get("href","")) if isinstance(d,dict) and d.get("href") else None

def norm(x):return re.sub(r"[^a-z0-9]","",str(x).lower())
def exact_names(df):
    # Header-defined species identity only. Do not choose columns by overlap.
    c={norm(x):x for x in df.columns}
    for name in ["species","speciesname","scientificname","binomial","spp","taxon","taxonname"]:
        if name in c:
            s=df[c[name]].astype("string").str.strip().str.replace(r"\s+"," ",regex=True)
            if s.str.fullmatch(r"[A-Z][a-z-]+ [a-z][a-z-]+").fillna(False).mean()>=.5:
                return s,c[name]
    if "genus" in c and any(k in c for k in ["species","specificepithet","epithet"]):
        k=next(k for k in ["species","specificepithet","epithet"] if k in c)
        s=df[c["genus"]].astype("string").str.strip()+" "+df[c[k]].astype("string").str.strip()
        return s,c["genus"]+"+"+c[k]
    return None,None

def inspect_csv(b,name,reg,out,src):
    try:df=pd.read_csv(io.BytesIO(b),low_memory=False)
    except Exception as e:return {"status":"csv_parse_failed","exception":type(e).__name__}
    info={"rows":len(df),"columns":[str(x) for x in df],"sha256":sha(b)}
    n,col=exact_names(df)
    if n is None:return info|{"status":"requires_schema_review"}
    names=pd.DataFrame({"species":n}).dropna().drop_duplicates()
    names=names[names.species.str.fullmatch(r"[A-Z][a-z-]+ [a-z][a-z-]+")]
    j=names.merge(reg,on="species",how="left",validate="one_to_one",indicator=True)
    info.update(status="name_overlap_only",identity_columns=col,exact_binomial_species=len(names),fcp_species=int(j._merge.eq("both").sum()),temporal_species=int(j.eligible.eq(True).sum()))
    j[j._merge.eq("both")].drop(columns="_merge").to_csv(out/(src+"_"+Path(name).stem+"_exact_species_matches.csv"),index=False)
    # Record source schema; no species-wide FST inference before reviewing
    # marker type, sampling span, repeated studies and estimator definitions.
    return info

def dryad_source(sid,c,reg,out):
    log=[];res={"doi":c["doi"],"unit":c["unit"],"requests":log,"files":{}}
    u=BASE+"/api/v2/datasets/"+quote("doi:"+c["doi"],safe="")
    d=parse_json(get(u,log,"dataset_metadata",2_000_000))
    if not isinstance(d,dict):return res|{"status":"metadata_unavailable"}
    res["title"]=d.get("title");res["identifier"]=d.get("identifier");res["version"]=d.get("versionNumber");res["license"]=d.get("license")
    vu=href(d,"stash:version")
    if vu is None:
        # Dataset metadata may link to the versions collection instead.
        vu=href(d,"stash:versions")
        v=parse_json(get(vu,log,"version_list",2_000_000)) if vu else None
        entries=(v or {}).get("_embedded",{}).get("stash:versions",[]) if isinstance(v,dict) else []
        if not entries:return res|{"status":"no_public_version_link"}
        entry=max(entries,key=lambda x:x.get("versionNumber",0));vu=href(entry,"self")
    v=parse_json(get(vu,log,"version_metadata",2_000_000)) if vu else None
    if not isinstance(v,dict):return res|{"status":"version_unavailable"}
    res["version_metadata"]={"versionNumber":v.get("versionNumber"),"id":v.get("id")}
    fu=href(v,"stash:files")
    f=parse_json(get(fu,log,"file_metadata",4_000_000)) if fu else None
    if not isinstance(f,dict):return res|{"status":"file_metadata_unavailable"}
    entries=f.get("_embedded",{}).get("stash:files",[])
    res["file_inventory"]=[{"path":x.get("path"),"size":x.get("size"),"digest":x.get("digest"),"digestType":x.get("digestType"),"download":href(x,"stash:download")} for x in entries]
    # Exactly one ordinary public download attempt per selected file. Do not
    # retry authorization failures or reconstruct bytes from search previews.
    for name in c["files"]:
        hits=[x for x in entries if Path(x.get("path","")).name==name]
        if len(hits)!=1:
            res["files"][name]={"status":"file_identity_unresolved","matches":len(hits)};continue
        x=hits[0];url=href(x,"stash:download")
        if not url:res["files"][name]={"status":"download_link_absent"};continue
        b=get(url,log,name,20_000_000)
        if b is None:res["files"][name]={"status":"public_download_unavailable"};continue
        if x.get("size") is not None and len(b)!=int(x["size"]):
            res["files"][name]={"status":"size_mismatch","observed_bytes":len(b),"expected":x["size"]};continue
        digest=x.get("digest");typ=str(x.get("digestType","")).lower().replace("-","")
        if digest and typ in ("sha256","md5","sha1") and hashlib.new(typ,b).hexdigest()!=digest:
            res["files"][name]={"status":"digest_mismatch"};continue
        if name.endswith(".csv"):res["files"][name]=inspect_csv(b,name,reg,out,sid)
        elif name.endswith(".zip"):
            try:
                with zipfile.ZipFile(io.BytesIO(b)) as z:
                    assert z.testzip() is None
                    # Do not extract untrusted archive to the filesystem.
                    res["files"][name]={"status":"archive_verified_requires_vertex_schema_review","sha256":sha(b),"members":[{"path":i.filename,"bytes":i.file_size} for i in z.infolist() if not i.is_dir()]}
            except (zipfile.BadZipFile,AssertionError):res["files"][name]={"status":"invalid_zip"}
        else:
            try:
                text=b.decode("utf-8-sig")
                res["files"][name]={"status":"text_acquired","sha256":sha(b),"lines":len(text.splitlines()),"schema_review_excerpt":text[:12000]}
            except UnicodeDecodeError:res["files"][name]={"status":"unsupported_text_encoding","sha256":sha(b)}
    res["status"]="file_intake_complete"
    return res

def encelia(reg):
    import gzip
    log=[];res={"reference":"Singhal et al. 2024, doi:10.1002/ajb2.16413","source_commit":ENCELIA_HEAD,"requests":log,"files":{},"atlas_exact_species_match":bool(reg.species.eq("Encelia farinosa").any()),"atlas_temporal_eligible":bool(reg.loc[reg.species.eq("Encelia farinosa"),"eligible"].eq(True).any())}
    field=None;samples=[]
    for path,h in ENCELIA_FILES.items():
        b=get("https://raw.githubusercontent.com/singhal/farinosa/"+ENCELIA_HEAD+"/"+path,log,path)
        if b is None:res["files"][path]={"status":"unavailable"};continue
        blob=hashlib.sha1(("blob "+str(len(b))+"\0").encode()+b).hexdigest()
        assert blob==h,(path,"git blob mismatch")
        info={"status":"verified_exact_git_blob","git_blob":blob,"bytes":len(b),"sha256":sha(b)}
        if path.endswith(".csv"):
            field=pd.read_csv(io.BytesIO(b));assert {"latitude","longitude","black","yellow","notes"}<=set(field.columns)
            info.update(rows=len(field),coordinate_rows=int(field[["latitude","longitude"]].notna().all(axis=1).sum()),unique_coordinate_pairs=len(field[["latitude","longitude"]].drop_duplicates()),reported_black=int(field.black.sum()),reported_yellow=int(field.yellow.sum()))
        else:
            with gzip.GzipFile(fileobj=io.BytesIO(b)) as z:
                for l in z:
                    if l.startswith(b"#CHROM"):
                        samples=l.decode().strip().split("\t")[9:];break
            assert samples and len(set(samples))==len(samples)
            info.update(vcf_header_samples=len(samples),sample_ids=samples)
        res["files"][path]=info
    res["status"]="genotype_and_field_file_qualification_only"
    res["blocking_metadata"]=["Original Figure2.R requires metadata/Encelia_Samples - GENERAL.csv and metadata/sample_colors.csv; these were not present in the inspected source tree.","Field notes are not a complete verified individual-to-coordinate and individual-to-colour key. Do not reconstruct a genotype-to-population match by guessing from locality names."]
    return res

def main():
    p=argparse.ArgumentParser();p.add_argument("--parent",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    assert sha(a.parent.read_bytes())==PARENT_SHA
    with zipfile.ZipFile(a.parent) as z:
        assert z.testzip() is None
        reg=pd.read_csv(z.open("species_coverage_4475.csv"))[["inat_taxon_id","species","eligible","dated_observations"]]
    assert len(reg)==4475 and reg.species.is_unique and reg.eligible.sum()==1332
    a.out.mkdir(parents=True,exist_ok=True)
    j={"stage":"Public genetic source qualification and exact FCP taxonomic support",
       "fcp_parent_sha256":PARENT_SHA,"fcp_source_species":4475,"fcp_temporal_species":1332,
       "sources":{},"scope":"Independent data source intake only. Species-wide Fst, neutral heterozygosity, pairwise Fst and genomic sample-level differences are not interchangeable. No biological effect is estimated before verified source semantics and matched spatial support. One public acquisition attempt per source file; missing bytes or metadata are not zero overlap."}
    for sid,c in SOURCES.items():j["sources"][sid]=dryad_source(sid,c,reg,a.out)
    j["sources"]["encelia"]=encelia(reg)
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    # Concise log excludes raw schema text and full archive listings.
    log={k:{"status":v["status"],"files":{f:{q:x[q] for q in ("status","bytes","rows","exact_binomial_species","fcp_species","temporal_species","vcf_header_samples","reported_black","reported_yellow","unique_coordinate_pairs") if q in x} for f,x in v.get("files",{}).items()},"requests":[{q:x[q] for q in ["label","http_status","status","bytes"] if q in x} for x in v["requests"]]} for k,v in j["sources"].items()}
    print("FCP_GENETIC_SOURCE_INTAKE_COMPLETE",json.dumps(log,allow_nan=False),flush=True)
if __name__=="__main__":main()
