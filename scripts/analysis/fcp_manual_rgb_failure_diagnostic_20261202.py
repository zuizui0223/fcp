#!/usr/bin/env python3
"""Diagnose archived failures for the exact 18 RGB-reference observations.
The prior successful comparator supplies the observation-photo identities and
current metadata tiers. Do not refetch or reclassify the photos, and do not
reinterpret diagnostic flags as independently established biological causes.
"""
import argparse,collections,hashlib,io,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd

RGB_ZIP_SHA="e94ae85aedcabc2343ab41518b27d9a3ed277de0b914bf8747e53711b0075137"
PHOTO_SHA="8e7f10f0427927208485b2da6fa9c46bb681d6f3611e53b8dfdc606cfc8dabe6"
STR=("measurement_status","roi_status","failure_reasons")
NUM=("flower_effective_pixels","background_effective_pixels","horizontal_flip_mask_iou",
     "horizontal_flip_colour_delta_e","mask_pixels","nuisance_pixel_fraction")

def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()
def member(z,name):
    n=[k for k in z.namelist() if Path(k).name==name]
    assert len(n)==1,(name,len(n))
    return z.read(n[0])
def metrics(g):
    d={}
    for k in NUM:
        a=pd.to_numeric(g[k],errors="coerce").to_numpy(float)
        a=a[np.isfinite(a)]
        d[k]={"finite_n":len(a),"min":float(a.min()) if len(a) else None,
              "median":float(np.median(a)) if len(a) else None,
              "max":float(a.max()) if len(a) else None}
    return d
def panel(g):
    out={"n":len(g),"classified":int(g.classified.sum()),"unclassified":int((~g.classified).sum())}
    for b,k in ((True,"classified"),(False,"unclassified")):
        q=g[g.classified.eq(b)]
        out[k+"_diagnostics"]={"n":len(q),
              "archived_exact_field_counts":{x:{str(a):int(n) for a,n in q[x].fillna("<missing>").astype(str).value_counts().items()} for x in STR},
              "numeric_diagnostics":metrics(q)}
    return out
def main():
    p=argparse.ArgumentParser()
    for k in ("photos","prior","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    assert sha(a.photos)==PHOTO_SHA and sha(a.prior)==RGB_ZIP_SHA
    with zipfile.ZipFile(a.prior) as z:
        prior=json.loads(member(z,"results.json"))
        m=pd.read_csv(io.BytesIO(member(z,"matched_observation_ledger.csv")))
    assert prior["source_photo_sha256"]==PHOTO_SHA
    assert len(m)==18 and m.observation_id.is_unique and m.photo_id.is_unique
    assert m.species.eq("Erysimum capitatum").all() and m.reference_group.eq("high_saturation").all()
    assert m.classified.sum()==9 and m.current_primary_photo_match.sum()==15 and m.only_current_photo_match.sum()==9
    cols=["photo_id","observation_id","species","global_classifiable",*STR,*NUM]
    raw=pd.read_csv(a.photos,usecols=cols,low_memory=False)
    assert len(raw)==447500 and raw.photo_id.is_unique
    q=raw[raw.species.eq("Erysimum capitatum")].copy()
    assert len(q)==100
    q["classified"]=q.global_classifiable.astype(str).str.lower().isin(("true","1","yes"))
    assert q.classified.sum()==60
    d=m.merge(q,on=["photo_id","observation_id","species"],validate="one_to_one",suffixes=("","_archive"))
    assert len(d)==18 and d.classified.eq(d.classified_archive).all()
    prior_primary=panel(d[d.current_primary_photo_match])
    prior_single=panel(d[d.only_current_photo_match])
    assert prior_primary["classified"]==8 and prior_single["classified"]==6
    out={"source_photo_sha256":PHOTO_SHA,"source_prior_zip_sha256":RGB_ZIP_SHA,
         "source_prior_run":46851421299,"all_exact_matches":panel(d),
         "current_primary_matches":prior_primary,"current_sole_photo_matches":prior_single,
         "all_original_focal_species":panel(q),"nonmatched_focal_species":panel(q[~q.photo_id.isin(d.photo_id)]),
         "scope":"Exact 18 prior reference matches; original failure reasons and measurement/ROI QC fields, preserved verbatim with counts. Diagnostic flags identify the archive's reasons for rejection, not actual independently verified floral organs. Reference lacks historical photo ID; no new images, reclassification, phenotype error rate, significance or generalization. Nonmatched focal panel descriptive only."}
    a.out.mkdir(parents=True,exist_ok=True)
    (a.out/"results.json").write_text(json.dumps(out,indent=2,allow_nan=False)+"\n")
    print("FCP_RGB_FAILURE_DIAGNOSTIC_COMPLETE",json.dumps(out,allow_nan=False),flush=True)
if __name__=="__main__":main()
