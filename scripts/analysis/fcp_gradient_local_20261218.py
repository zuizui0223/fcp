#!/usr/bin/env python3
"""Same-species, same-month distance allocation of recurring colour contrasts."""
import argparse,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from pyproj import Transformer,Geod
from fcp_geographic_colour_persistence_20261206 import (
    load_original,all_coords_ok,xy,PHOTO_LABELS,FRACTIONS,CAT,PAL,COLS,
    contrasts,year_split,sha,PHOTO_SHA
)
# Exact artifact digest from verified #299 receipt (not a recompressed ZIP).
PARENT="6df7b60e88f417ea43bd8217e34b1d1a1778fc15b342730c9ba1b27e2cc43311"
KINDS=("categorical","continuous")
KEYS=["species","month","x1","y1","x2","y2"]
DISTANCE=250.
MIN_PER_BAND=3
FLOOR=.01
MIN_TAXA=100
MIN_GENERA=40
BOOT=4999
SEED=20261211

def main():
    p=argparse.ArgumentParser()
    for k in ("photos","parent","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    assert sha(a.photos)==PHOTO_SHA and sha(a.parent)==PARENT
    with zipfile.ZipFile(a.parent) as z:
        assert z.testzip() is None
        old=pd.read_csv(z.open("parent_pairs.csv"))
    assert len(old)==10647 and old.species.nunique()==1332 and not old.duplicated(KEYS).any()
    raw,d=load_original(a.photos);assert len(raw)==447500 and len(d)==227107
    q=d.loc[all_coords_ok(d)&d.latitude.abs().lt(86)&d.longitude.lt(180)&d.date.notna()&d.observation_id.notna()].copy()
    q["year"]=q.date.dt.year.astype(int);q["month"]=q.date.dt.month.astype(int)
    xx,yy=xy(q.latitude,q.longitude);q["ix"]=np.floor(xx/100000).astype(int);q["iy"]=np.floor(yy/100000).astype(int)
    for k,label in zip(CAT,PHOTO_LABELS):q[k]=q.morph.eq(label).astype(float)
    for i,k in enumerate(PAL):q[k]=np.sqrt(np.array([x[i] for x in q.palette_norm9]))
    key=["inat_taxon_id","species","year","month","ix","iy"]
    distinct=q[["observation_id"]+key].drop_duplicates()
    conflict=distinct.groupby("observation_id").size()
    q=q.loc[~q.observation_id.isin(conflict[conflict.gt(1)].index)]
    obs=q.groupby(["observation_id"]+key,sort=True)[COLS].mean().reset_index()
    assert len(obs)==227107 and obs.observation_id.is_unique
    out=[]
    for sp,g in obs[obs.species.isin(old.species)].groupby("species",sort=True):
        cut=year_split(g)
        annual=g.assign(era=(g.year>cut).astype(int)).groupby(["ix","iy","month","era","year"])[COLS].mean()
        j=annual.groupby(level=[0,1,2,3]).mean().unstack("era").dropna()
        j.columns=[c+"_"+str(e) for c,e in j.columns]
        j=j.reset_index()
        j=j[j.groupby("month").ix.transform("size")>=2].copy()
        j["species"]=sp
        j["cut"]=cut
        out.append(j)
    t=pd.concat(out,ignore_index=True)
    n=t.groupby(["species","month"]).size()
    assert (n*(n-1)//2).sum()==10647
    t.to_csv(a.out/"cells.csv",index=False)
    print(len(t),CAT,PAL)
if __name__=="__main__":main()
