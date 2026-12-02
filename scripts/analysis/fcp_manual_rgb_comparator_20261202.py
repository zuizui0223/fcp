#!/usr/bin/env python3
"""Reference RGB values selected by human readers (Luong et al. 2023).
Fixed source-to-source observation-ID comparison, no new images or AI labels.
Exact archived photo identity is not supplied by the published RGB table.
"""
import argparse, hashlib, json, time
from pathlib import Path
import numpy as np
import pandas as pd
import requests
from scipy.stats import spearmanr
from fcp_full4475_hypothesis_census_20261021 import load_original,SOURCE_SHA,TOTAL_ROWS,TOTAL_TAXA,CLASSIFIABLE_ROWS

REFERENCE_COMMIT="7b3e94da8dc4f0f19949d8c520c3d17b39da7b8a"
REFERENCE_BLOB="4708ced3ad26075aba6bd81a98c4cb3384676c63"
REFERENCE_URL=f"https://raw.githubusercontent.com/bencarter125/FlowerColor/{REFERENCE_COMMIT}/ErysimumData.csv"
SAT_HIGH=.50
SAT_PALE=.15
V_MIN=.20
V_PALE=.70

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def blob(b):return hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()
def integer_id(x):
    q=pd.to_numeric(x,errors="coerce")
    return q.where(q.notna() & (q>0) & (q%1==0)).astype("Int64")
def read_reference(p):
    assert blob(p.read_bytes())==REFERENCE_BLOB
    d=pd.read_csv(p,low_memory=False)
    required=["iNatID","species","Nclicks","Rmean","Gmean","Bmean","year","month","day"]
    assert set(required)<=set(d)
    d["observation_id"]=integer_id(d.iNatID)
    d["reference_species"]=d.species.astype(str).str.strip()
    rgb=d[["Rmean","Gmean","Bmean"]].apply(pd.to_numeric,errors="coerce").to_numpy(float)
    valid=np.isfinite(rgb).all(axis=1)&(rgb>=0).all(axis=1)&(rgb<=255).all(axis=1)
    n=pd.to_numeric(d.Nclicks,errors="coerce")
    ok=valid&d.observation_id.notna().to_numpy()&n.gt(0).to_numpy()
    d=d.loc[ok].copy();rgb=rgb[ok]/255.
    v=rgb.max(axis=1)
    sat=np.divide(v-rgb.min(axis=1),v,out=np.zeros_like(v),where=v>0)
    d["reference_saturation_of_mean_RGB"]=sat
    d["reference_value_of_mean_RGB"]=v
    d["reference_group"]=np.select([(sat>=SAT_HIGH)&(v>=V_MIN),(sat<=SAT_PALE)&(v>=V_PALE)],["high_saturation","pale"],default="intermediate")
    return d

def current_photos(ids):
    # The author used the primary photo accessible to the iNaturalist app
    # in the study period. Current API ordering is a weaker identity check.
    result={};errors=[]
    with requests.Session() as s:
        s.headers["User-Agent"]="FCP academic colour comparison / observation metadata"
        for i in range(0,len(ids),20):
            q=ids[i:i+20]
            try:
                r=s.get("https://api.inaturalist.org/v1/observations",params={"id":",".join(map(str,q)),"per_page":len(q)},timeout=(10,25))
                r.raise_for_status()
                for o in r.json()["results"]:
                    if int(o["id"]) not in q:continue
                    ps=[int(p["id"]) for p in o.get("photos",[]) if p.get("id") is not None]
                    result[int(o["id"])]=ps
            except Exception as e:errors.append({"batch":i//20,"type":type(e).__name__})
            time.sleep(1.1)
    return result,errors

def summarize(d):
    out={"n":len(d),"species":int(d.species.nunique()),"classified":int(d.classified.sum())}
    q=d[d.classified].copy()
    out["white_labels"]=int(q.morph.eq("white").sum())
    out["mean_white_palette"]=float(q.palette_white.mean()) if len(q) else None
    g={}
    for k in ("high_saturation","pale","intermediate"):
        p=d[d.reference_group.eq(k)];c=p[p.classified]
        g[k]={"n":len(p),"classified":len(c),"white_labels":int(c.morph.eq("white").sum()),
              "mean_white_palette":float(c.palette_white.mean()) if len(c) else None}
    out["reference_groups"]=g
    if len(q)>=10 and q.palette_white.nunique()>1 and q.reference_saturation_of_mean_RGB.nunique()>1:
        out["spearman_saturation_vs_white_palette_descriptive"]=float(spearmanr(q.reference_saturation_of_mean_RGB,q.palette_white).statistic)
    else:out["spearman_saturation_vs_white_palette_descriptive"]=None
    return out

def main():
    p=argparse.ArgumentParser()
    for k in ("photos","reference","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
    original_ref=pd.read_csv(a.reference,low_memory=False)
    ref=read_reference(a.reference)
    n_dup=int(ref.observation_id.duplicated(keep=False).sum())
    ref=ref[~ref.observation_id.duplicated(keep=False)].copy()
    raw,cl=load_original(a.photos)
    assert len(raw)==TOTAL_ROWS and len(cl)==CLASSIFIABLE_ROWS and raw.inat_taxon_id.nunique()==TOTAL_TAXA
    raw["observation_id"]=integer_id(raw.observation_id)
    raw["photo_id"]=integer_id(raw.photo_id)
    cl["photo_id"]=integer_id(cl.photo_id)
    pal=cl[["photo_id","palette_norm9"]].copy()
    pal["palette_white"]=pal.palette_norm9.map(lambda x:float(x[0]))
    raw=raw.merge(pal[["photo_id","palette_white"]],on="photo_id",how="left",validate="one_to_one")
    raw["classified"]=raw.palette_white.notna()
    assert raw.classified.sum()==CLASSIFIABLE_ROWS
    raw=raw[raw.observation_id.notna()]
    join=raw.merge(ref[["observation_id","reference_species","Nclicks","year","month","day",
          "Rmean","Gmean","Bmean","reference_saturation_of_mean_RGB","reference_value_of_mean_RGB","reference_group"]],
          on="observation_id",how="inner",validate="many_to_one",suffixes=("","_ref"))
    n_join=len(join)
    n_join_obs=int(join.observation_id.nunique())
    join["species_exact"]=join.species.eq(join.reference_species)
    same=join[join.species_exact].copy()
    # Keep all matching photo rows in the opportunity ledger. For the
    # observation-only comparison, retain only observations with a single
    # archived FCP photo, no choosing by colour. Current-primary matches
    # can also be identified in observations with several archived photos.
    sizes=join.groupby("observation_id").size()
    same["only_one_fcp_photo"]=same.observation_id.map(sizes).eq(1)
    ids=sorted(map(int,same.observation_id.unique()))
    photos,errors=current_photos(ids)
    same["current_metadata_available"]=same.observation_id.map(lambda x:int(x) in photos).astype(bool)
    same["current_primary_photo_match"]=pd.Series([bool(photos.get(int(o),[])) and photos[int(o)][0]==int(p) for o,p in zip(same.observation_id,same.photo_id)],index=same.index,dtype=bool)
    same["only_current_photo_match"]=pd.Series([photos.get(int(o),[])==[int(p)] for o,p in zip(same.observation_id,same.photo_id)],index=same.index,dtype=bool)
    # Use the recorded dates only as a check on the observation join,
    # not as a replacement for missing historical photo identifiers.
    dt=pd.to_datetime(same.observed_on,errors="coerce",utc=True,format="mixed")
    for k,x in (("year",dt.dt.year),("month",dt.dt.month),("day",dt.dt.day)):
        refname=k+"_ref" if k+"_ref" in same else k
        same["date_"+k+"_agrees"]=x.eq(pd.to_numeric(same[refname],errors="coerce"))
    same["date_agrees"]=same[["date_year_agrees","date_month_agrees","date_day_agrees"]].all(axis=1)
    obs=same[same.only_one_fcp_photo].copy()
    primary=same[same.current_primary_photo_match].copy()
    single=same[same.only_current_photo_match].copy()
    assert not any(x.observation_id.duplicated().any() for x in (obs,primary,single))
    out={"source_reference_commit":REFERENCE_COMMIT,"source_reference_git_blob":REFERENCE_BLOB,"source_reference_sha256":sha(a.reference),
         "source_photo_sha256":SOURCE_SHA,"source_photo_n":TOTAL_ROWS,"source_taxa":TOTAL_TAXA,"source_classified":CLASSIFIABLE_ROWS,
         "reference_raw_rows":len(original_ref),"reference_valid_rows_before_duplicate_exclusion":len(ref)+n_dup,
         "reference_duplicate_id_rows_excluded":n_dup,"reference_unique_valid_observations":len(ref),
         "reference_species_counts":{str(k):int(v) for k,v in ref.reference_species.value_counts().items()},
         "all_id_matched_photos":n_join,"all_id_matched_observations":n_join_obs,
         "exact_species_matched_photos":len(same),"exact_species_matched_observations":len(ids),
         "other_taxonomic_labels_matched_photos":n_join-len(same),
         "metadata_error_batches":errors,"current_metadata_observations":len(photos),
         "raw_photo_columns":list(pd.read_csv(a.photos,nrows=0).columns),
         "operational_rgb_groups":{"high_saturation_min":SAT_HIGH,"high_value_min":V_MIN,"pale_saturation_max":SAT_PALE,"pale_value_min":V_PALE},
         "observation_single_fcp_photo":summarize(obs),"current_primary_match":summarize(primary),
         "current_only_photo_match":summarize(single),
         "date_agreement_counts":{"matched_photo_rows":len(same),"all_calendar_components_agree":int(same.date_agrees.sum())},
         "per_species_current_primary":{str(k):summarize(v) for k,v in primary.groupby("species")},
         "scope":"Author-provided manually selected RGB summaries from a western North American Erysimum complex, joined to FCP via exact iNaturalist observation ID and exact species name. The reference lacks historical photo IDs; current API primary/single-photo matches are stronger but not proof of historical image identity. Saturation and value are calculated from published mean RGB, not mean pixel saturation, and thresholds are descriptive operational indicators, not morph labels. No population-wide accuracy, individual true petal colour, chemical pigment inference, causal climate correction or p-values. No image copying, no observer split, no new human or AI scores."}
    fields=["observation_id","photo_id","inat_taxon_id","species","classified","morph","palette_white","reference_species","Nclicks","Rmean","Gmean","Bmean","reference_saturation_of_mean_RGB","reference_value_of_mean_RGB","reference_group","only_one_fcp_photo","current_metadata_available","current_primary_photo_match","only_current_photo_match","date_agrees"]
    same[fields].to_csv(a.out/"matched_observation_ledger.csv",index=False)
    (a.out/"results.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FCP_MANUAL_RGB_COMPARATOR_COMPLETE",json.dumps(out,allow_nan=False),flush=True)

if __name__=="__main__":main()
