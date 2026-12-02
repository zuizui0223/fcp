#!/usr/bin/env python3
"""Audit the full frozen photographic rejection mechanism and retained data.
No rejection threshold changes, no failed-photo colour reconstruction.
Raw rejected-region palette counts, if present, are unvalidated proxies.
"""
import argparse,collections,hashlib,json
from pathlib import Path
import numpy as np
import pandas as pd

PHOTO_SHA="8e7f10f0427927208485b2da6fa9c46bb681d6f3611e53b8dfdc606cfc8dabe6"
HUES=("white","yellow","orange","red","pink","magenta","purple","blue","bronze")
PAL=["palette_count_"+k for k in HUES]
FRAC=["flower_fraction_"+k for k in HUES]
NUM=["flower_effective_pixels","background_effective_pixels","horizontal_flip_mask_iou",
     "horizontal_flip_colour_delta_e","mask_pixels","nuisance_pixel_fraction"]
MASK="horizontal_flip_mask_instability"
COLOUR="horizontal_flip_colour_instability"
N=447500
NC=227107
NT=4475

def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def counts(s):return {str(k):int(v) for k,v in s.value_counts(dropna=False).items()}
def quant(s):
    x=pd.to_numeric(s,errors="coerce").to_numpy(float)
    x=x[np.isfinite(x)]
    return {"finite_n":len(x),"min":float(x.min()) if len(x) else None,
            "median":float(np.median(x)) if len(x) else None,
            "max":float(x.max()) if len(x) else None}
def availability(d,mask):
    q=d.loc[mask]
    return {"n":len(q),"positive_complete_raw_palette":int(q.raw_palette_valid.sum()),
            "positive_complete_stored_fraction":int(q.fraction_valid.sum()),
            "diagnostic_metrics":{k:quant(q[k]) for k in NUM},
            "measurement_status":counts(q.measurement_status.fillna("<missing>")),
            "roi_status":counts(q.roi_status.fillna("<missing>"))}

def main():
    p=argparse.ArgumentParser();p.add_argument("--photos",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    assert sha(a.photos)==PHOTO_SHA
    cols=["inat_taxon_id","species","photo_id","global_classifiable","measurement_status","roi_status","failure_reasons",*PAL,*FRAC,*NUM]
    d=pd.read_csv(a.photos,usecols=cols,low_memory=False)
    assert len(d)==N and d.photo_id.is_unique and d.inat_taxon_id.nunique()==NT
    assert d.groupby("inat_taxon_id").size().eq(100).all()
    cl=d.global_classifiable.astype(str).str.lower().isin(("true","1","yes"))
    assert int(cl.sum())==NC
    flag=d.failure_reasons.fillna("").astype(str)
    # Split archived multi-reason field; count each flag once per record.
    tokens=flag.map(lambda x:tuple(sorted({k.strip() for k in x.split(";") if k.strip()})))
    fail=~cl
    fm=tokens.map(lambda x:MASK in x)
    fc=tokens.map(lambda x:COLOUR in x)
    other=tokens.map(lambda x:any(k not in (MASK,COLOUR) for k in x))
    d["rejection_group"]=np.select([cl,fail&~other&fm&~fc,fail&~other&fc&~fm,
        fail&~other&fm&fc,fail&other,fail&~fm&~fc&~other],
        ["accepted","flip_mask_only","flip_colour_only","flip_both_only","other_flags_present","no_recorded_flag"],default="unexpected")
    assert not d.rejection_group.eq("unexpected").any()
    P=d[PAL].apply(pd.to_numeric,errors="coerce").to_numpy(float)
    F=d[FRAC].apply(pd.to_numeric,errors="coerce").to_numpy(float)
    pn=np.sum(P,axis=1);fn=np.sum(F,axis=1)
    pv=np.isfinite(P).all(axis=1)&(P>=0).all(axis=1)&(pn>0)
    fv=np.isfinite(F).all(axis=1)&(F>=0).all(axis=1)&(fn>0)
    d["raw_palette_valid"]=pv
    d["fraction_valid"]=fv
    # Do not derive or store a rejected-photo label or hue estimate.
    # Verify whether a raw-count representation matches accepted fractions.
    both=cl.to_numpy()&pv&fv
    dev=np.abs(P[both]/pn[both,None]-F[both]/fn[both,None])
    raw_to_fraction={"accepted_both_available_n":int(both.sum()),
                     "max_abs_normalized_difference":float(dev.max()) if len(dev) else None,
                     "all_match_1e_6":bool(np.all(dev<=1e-6)) if len(dev) else None}
    fcount=collections.Counter(k for t in tokens[fail] for k in t)
    group_counts=counts(d.rejection_group)
    assert sum(group_counts.values())==N
    pure=fail&~other&(fm|fc)
    q=d.assign(accepted=cl,failed=fail,pure_flip_rejected=pure,
               any_flip_rejected=fail&(fm|fc),rejected_with_raw_palette=fail&pv,
               rejected_with_fraction=fail&fv).groupby(["inat_taxon_id","species"],sort=True).agg(
        accepted=("accepted","sum"),rejected=("failed","sum"),pure_flip_rejected=("pure_flip_rejected","sum"),
        any_flip_rejected=("any_flip_rejected","sum"),
        rejected_with_raw_palette=("rejected_with_raw_palette","sum"),
        rejected_with_fraction=("rejected_with_fraction","sum")).reset_index()
    assert len(q)==NT and q.accepted.sum()==NC and q.rejected.sum()==N-NC
    q["pure_flip_share_of_rejected"]=q.pure_flip_rejected/q.rejected.where(q.rejected.gt(0))
    out={"source_photo_sha256":PHOTO_SHA,"source_photos":N,"source_taxa":NT,"classified":NC,"rejected":N-NC,
         "source_rejection_groups":group_counts,
         "rejected_exact_failure_strings":counts(flag[fail].replace("","<missing>")),
         "rejected_flag_counts_nonexclusive":dict(fcount),
         "rejected_any_flip_flag":int((fail&(fm|fc)).sum()),
         "rejected_only_flip_flags":int(pure.sum()),
         "pure_flip_share_of_all_rejected":float(pure.sum()/fail.sum()),
         "species_with_rejections":int(q.rejected.gt(0).sum()),
         "species_with_only_flip_rejected_records":int(q.pure_flip_rejected.gt(0).sum()),
         "median_species_pure_flip_share_among_rejected":float(q.pure_flip_share_of_rejected.median()),
         "accepted_vs_rejected":{"accepted":availability(d,cl),"rejected":availability(d,fail),
                                 "pure_flip_rejected":availability(d,pure)},
         "retained_data_by_rejection_group":{k:availability(d,d.rejection_group.eq(k)) for k in sorted(group_counts)},
         "raw_palette_agreement_with_accepted_fraction":raw_to_fraction,
         "scope":"Complete original source census of recorded rejection flags and retained numeric fields. Counts are not an independently measured false rejection rate or true colour-dependent missingness. Multiple flags may occur together; pure flip means no other recorded flags, not proven cause. Positive raw counts on rejected regions, if present, do not validate those regions or imply usable colour fractions. No failed-photo reconstruction, threshold relaxation, climate coefficient correction, observer split or p-values."}
    a.out.mkdir(parents=True,exist_ok=True)
    q.to_csv(a.out/"species_rejection_ledger.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    (a.out/"results.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FCP_FULL_REJECTION_CENSUS_COMPLETE",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
