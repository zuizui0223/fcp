#!/usr/bin/env python3
"""Source-authenticated L. parviflorus projection for exact reference matching."""
import argparse,hashlib,json
from pathlib import Path
import pandas as pd
import numpy as np

PHOTO_SHA="8e7f10f0427927208485b2da6fa9c46bb681d6f3611e53b8dfdc606cfc8dabe6"
TAXON=58965
HUES=("white","yellow","orange","red","pink","magenta","purple","blue","bronze")
FRACS=["flower_fraction_"+h for h in HUES]
COLS=["inat_taxon_id","species","observation_id","photo_id","observed_on","global_classifiable","morph","failure_reasons","measurement_status","roi_status","horizontal_flip_mask_iou","horizontal_flip_colour_delta_e",*FRACS]

def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):h.update(b)
    return h.hexdigest()

def main():
    p=argparse.ArgumentParser();p.add_argument("--photos",type=Path,required=True);p.add_argument("--out",type=Path,required=True);a=p.parse_args()
    assert sha(a.photos)==PHOTO_SHA
    d=pd.read_csv(a.photos,usecols=COLS,low_memory=False)
    assert len(d)==447500 and d.photo_id.is_unique and d.inat_taxon_id.nunique()==4475
    q=d.loc[d.inat_taxon_id.eq(TAXON),COLS].copy().sort_values("photo_id").reset_index(drop=True)
    assert len(q)==100 and q.species.eq("Leptosiphon parviflorus").all()
    q["classified"]=q.global_classifiable.astype(str).str.lower().isin(("true","1","yes"))
    assert q.classified.sum()==80 and q.loc[q.classified,"morph"].eq("white").sum()==62
    a.out.mkdir(parents=True,exist_ok=True)
    dst=a.out/"fcp_lparv_original100.csv"
    q.to_csv(dst,index=False,lineterminator="\n",float_format="%.17g")
    # Log only identifiers for the focal 100; actual label comparison
    # follows a separate, deterministic join to the user-supplied source.
    ids=[[int(o),int(p)] for o,p in zip(q.observation_id,q.photo_id)]
    j={"source_photo_sha256":PHOTO_SHA,"taxon_id":TAXON,"rows":len(q),"classified":int(q.classified.sum()),
       "classified_white":int(q.loc[q.classified,"morph"].eq("white").sum()),"projection_sha256":sha(dst),"identifiers_observation_photo":ids}
    (a.out/"projection.json").write_text(json.dumps(j,indent=2)+"\n")
    print("FCP_LPARV_PROJECTION_COMPLETE",json.dumps(j,allow_nan=False),flush=True)
if __name__=="__main__":main()
