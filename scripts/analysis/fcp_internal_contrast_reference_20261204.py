#!/usr/bin/env python3
"""Independent spectral internal-contrast covariate, not paired-organ geography.

Use authors' original internal contrast assessment as a species-level
reference. A source 'no' is not proven monochromatic anatomy. Join exact
species names to frozen FCP ledger; no inferred names or observer splits.
"""
import argparse,hashlib,io,json,re,csv
from pathlib import Path
import numpy as np
import pandas as pd
import requests

DOI="10.5061/dryad.v41ns1rtq"
RECORD=4435244
FILE="LeCroy_etal_reflectance_spectra_final.csv"
LEDGER_SHA="23d3daadc9799c2e7b5867d54ccc1ed98369ba79a81b72dc7f831e5197e63c49"
BOOT=4999
SEED=20261204
OUTCOMES={"conditional_photo_D":"D_photo_pairwise_unbiased",
          "classification_fraction":"classifiable_fraction",
          "original_geo_delta":"global_vs_local_50km_colour_mismatch_delta"}

def sha(b):return hashlib.sha256(b).hexdigest()
def download(url,cap=10_000_000):
    with requests.get(url,timeout=(10,40),stream=True,headers={"User-Agent":"FCP academic source comparator"}) as r:
        r.raise_for_status()
        b=bytearray()
        for c in r.iter_content(1<<16):
            b.extend(c)
            if len(b)>cap:raise ValueError("download exceeds fixed size limit")
    return bytes(b)

def acquire():
    m=json.loads(download(f"https://zenodo.org/api/records/{RECORD}"))
    assert int(m["id"])==RECORD and DOI in json.dumps(m).lower()
    assert "floral color properties of serpentine seep assemblages" in m["metadata"]["title"].lower()
    f=[x for x in m["files"] if x["key"]==FILE]
    assert len(f)==1
    f=f[0];u=f["links"].get("self") or f["links"].get("download")
    assert u and u.startswith("https://")
    b=download(u)
    assert len(b)==f["size"]
    alg,check=f["checksum"].split(":",1)
    assert hashlib.new(alg,b).hexdigest()==check
    return b,{"record":RECORD,"doi":DOI,"title":m["metadata"]["title"],
              "file":FILE,"url":u,"sha256":sha(b),"bytes":len(b),"published_checksum":f["checksum"],
              "license":m["metadata"].get("license")}

def summary(q,key):
    g=q.loc[q[key].notna()].copy()
    g=g[np.isfinite(g[key].to_numpy(float))]
    a=g.loc[g.internal_contrast,key].to_numpy(float)
    b=g.loc[~g.internal_contrast,key].to_numpy(float)
    out={"matched_species":len(g),"genera":int(g.genus.nunique()),
        "contrast_present_n":len(a),"contrast_not_recorded_n":len(b),
        "present_mean":float(a.mean()) if len(a) else None,
        "not_recorded_mean":float(b.mean()) if len(b) else None}
    out["present_minus_not_recorded"]=float(a.mean()-b.mean()) if len(a) and len(b) else None
    out["family3_interval"]=None
    if len(a)>=5 and len(b)>=5 and g.genus.nunique()>=10:
        blocks=[z[[key,"internal_contrast"]].to_numpy(float) for _,z in g.groupby("genus")]
        rng=np.random.default_rng(SEED); draws=[]
        for _ in range(BOOT):
            z=np.concatenate([blocks[i] for i in rng.integers(len(blocks),size=len(blocks))])
            x=z[z[:,1]==1,0];y=z[z[:,1]==0,0]
            if len(x) and len(y):draws.append(float(x.mean()-y.mean()))
        out["valid_cluster_bootstrap_draws"]=len(draws)
        if len(draws)>=int(.95*BOOT):
            out["family3_interval"]=[float(x) for x in np.quantile(draws,[.05/6,1-.05/6])]
    return out

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--ledger",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    assert sha(a.ledger.read_bytes())==LEDGER_SHA
    b,source=acquire()
    (a.out/FILE).write_bytes(b)
    # The published legend documents these exact field names. Header
    # normalization only removes whitespace and UTF-8 BOM.
    needed={"filename","species","Internal_contrast_estimated","Internal_contrast_detail"}
    expected={x.lower():x for x in needed}
    reader=csv.reader(io.StringIO(b.decode("utf-8-sig")))
    candidates=[];preview=[]
    for i in range(80):
        start=reader.line_num
        try: row=next(reader)
        except StopIteration: break
        norm=[x.strip().lower() for x in row]
        if set(expected)<=set(norm):
            candidates.append(start)
            break
        preview.append({"physical_row":start+1,"first_fields":[x[:100] for x in row[:8]]})
    print("FCP_INTERNAL_CONTRAST_HEADER_DIAGNOSTIC",json.dumps({"header_candidates":candidates,"prefix":preview[:20]},allow_nan=False),flush=True)
    assert len(candidates)==1,"Exact documented column names not found in CSV prefix"
    raw=pd.read_csv(io.BytesIO(b),skiprows=candidates[0],low_memory=False,encoding="utf-8-sig")
    raw.columns=[expected.get(x.strip().lower(),x.strip()) for x in raw.columns]
    assert needed<=set(raw),list(raw.columns[:25])
    lab=raw.Internal_contrast_estimated.fillna("<missing>").astype(str).str.strip()
    print("FCP_INTERNAL_CONTRAST_SOURCE_SCHEMA",json.dumps({
        "source":source,"rows":len(raw),"first_columns":list(raw.columns[:25]),
        "last_columns":list(raw.columns[-8:]),"species_raw":int(raw.species.nunique()),
        "contrast_values":{str(k):int(v) for k,v in lab.value_counts().items()},
        "detail_values":{str(k):int(v) for k,v in raw.Internal_contrast_detail.fillna("<missing>").astype(str).value_counts().items()}
    },allow_nan=False),flush=True)
    # Strict transparent interpretation of explicit yes/no labels only.
    # Any other coding is a schema blocker rather than a guessed mapping.
    mapping={"yes":True,"y":True,"true":True,"1":True,"1.0":True,
             "no":False,"n":False,"false":False,"0":False,"0.0":False}
    d=raw.loc[raw.species.notna()].copy()
    d["species"]=d.species.astype(str).str.strip()
    d["flag"]=lab.loc[d.index].str.lower().map(mapping)
    rows=[]
    excluded=[]
    for sp,g in d.groupby("species"):
        if g.flag.isna().any() or g.flag.nunique()!=1:
            excluded.append({"species":sp,"n":len(g),"source_flags":sorted(set(lab.loc[g.index]))})
            continue
        rows.append({"species":sp,"genus":sp.split()[0],"internal_contrast":bool(g.flag.iloc[0]),
                     "source_spectral_rows":len(g),"source_distinct_filenames":int(g.filename.nunique()),
                     "source_detail":sorted(set(g.Internal_contrast_detail.dropna().astype(str)))})
    q=pd.DataFrame(rows,columns=["species","genus","internal_contrast","source_spectral_rows","source_distinct_filenames","source_detail"])
    ledger=pd.read_csv(a.ledger,usecols=["species","inat_taxon_id","n_classified_photo","D_photo_pairwise_unbiased","global_vs_local_50km_colour_mismatch_delta","p_white_photo_label"],low_memory=False)
    assert len(ledger)==4475 and ledger.species.is_unique and ledger.inat_taxon_id.is_unique
    ledger["classifiable_fraction"]=ledger.n_classified_photo/100.
    m=q.merge(ledger,on="species",how="left",validate="one_to_one")
    exact=m[m.inat_taxon_id.notna()].copy()
    # All 3 outcome contrasts use identical preselected contrast exposure.
    # No numerical inference when support is sparse.
    result={"source":source,"ledger_sha256":LEDGER_SHA,"source_rows":len(raw),
        "source_taxon_strings":int(d.species.nunique()),"usable_flag_taxon_strings":len(q),
        "excluded_ambiguous_flag_taxa":excluded,"exact_name_fcp_overlap":len(exact),
        "source_flag_counts":{str(k):int(v) for k,v in q.internal_contrast.value_counts().items()},
        "matched_flag_counts":{str(k):int(v) for k,v in exact.internal_contrast.value_counts().items()},
        "outcome_contrasts":{k:summary(exact,v) for k,v in OUTCOMES.items()},
        "species":json.loads(m.to_json(orient="records")),
        "scope":"Exploratory cross-species comparison of author-recorded internal floral contrast, not a proof that unflagged species lack internal colour patterns. The source spectra were collected from multiple individuals in a local serpentine study, not matched to FCP images or a replicated within-species geographic organ panel. Species-level contrast flags may represent visible or UV heterogeneity. Exact-name match only. Outcomes: original conditional 4-state photographic mismatch, original accepted photo fraction, original range-wide-minus-50km mismatch. Group differences conditional on source study and FCP availability, not causal measurement bias; no estimates of biological polymorphism or within-flower part geography. Genus-block bootstrap and approximate Bonferroni family3 intervals only with >=5 species/group and >=10 genera. No additional observer split or threshold search."}
    (a.out/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    m.to_csv(a.out/"joined_species.csv",index=False)
    print("FCP_INTERNAL_CONTRAST_COMPLETE",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
