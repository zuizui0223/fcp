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

def parent_pairs(g):
    cut=year_split(g);assert cut is not None
    g=g.copy();g["era"]=(g.year>cut).astype(int)
    year=g.groupby(["ix","iy","month","era","year"],sort=True)[COLS].mean().reset_index()
    a=year.groupby(["ix","iy","month","era"],sort=True)[COLS].mean().reset_index()
    j=a.loc[a.era.eq(0)].drop(columns="era").merge(a.loc[a.era.eq(1)].drop(columns="era"),
        on=["ix","iy","month"],suffixes=("_early","_late"),validate="one_to_one")
    groups=[(mo,h) for mo,h in j.groupby("month",sort=True) if len(h)>=2]
    rows=[]
    for mo,h in groups:
        u,v=np.triu_indices(len(h),1)
        xx=h.ix.to_numpy(int);yy=h.iy.to_numpy(int)
        r=pd.DataFrame({"month":int(mo),"x1":xx[u],"y1":yy[u],"x2":xx[v],"y2":yy[v],
            "weight":1/(len(groups)*len(u))})
        for k,cols in zip(KINDS,(CAT,PAL)):
            z=contrasts(h[[v+"_early" for v in cols]].to_numpy(float),
                        h[[v+"_late" for v in cols]].to_numpy(float))
            r[k]=z[:,0];r[k+"_opportunity"]=(z[:,1]+z[:,2])/2
            assert np.all(r[k].abs()<=r[k+"_opportunity"]+1e-12)
        rows.append(r)
    return pd.concat(rows,ignore_index=True)

def distance_km(t):
    tr=Transformer.from_crs(6933,4326,always_xy=True)
    a,b=tr.transform((t.x1.to_numpy()+.5)*1e5,(t.y1.to_numpy()+.5)*1e5)
    c,d=tr.transform((t.x2.to_numpy()+.5)*1e5,(t.y2.to_numpy()+.5)*1e5)
    _,_,m=Geod(ellps="WGS84").inv(a,b,c,d)
    assert np.isfinite(m).all() and (m>0).all()
    return m/1000

def excess(cn,cf,an,af):
    total=an+af
    assert total>0
    return (cf-(af/total)*(cn+cf))/total

def bootstrap(t,col):
    h=list(t.groupby("genus",sort=True))
    n=len(t);ng=len(h)
    res={"taxa":n,"genera":ng,"estimate":float(t[col].mean()) if n else None,"family4_interval":None,
         "status":"estimable_exploratory" if n>=MIN_TAXA and ng>=MIN_GENERA else "insufficient_support"}
    if res["status"]!="estimable_exploratory":return res
    ix=np.random.default_rng(SEED).integers(0,ng,size=(BOOT,ng))
    sums=np.array([a[col].sum() for _,a in h])
    den=np.array([len(a) for _,a in h])[ix].sum(1)
    z=sums[ix].sum(1)/den
    res.update(family4_interval=np.quantile(z,[.00625,.99375]).tolist(),
        positive=int((t[col]>1e-12).sum()),negative=int((t[col]<-1e-12).sum()),near_zero=int((t[col].abs()<=1e-12).sum()))
    return res

def summarize(t):
    t=t.copy();t["distance_km"]=distance_km(t)
    t["band"]=np.where(t.distance_km<=DISTANCE,"near","far")
    counts=t.groupby(["species","month","band"]).size().unstack(fill_value=0).reindex(columns=["near","far"],fill_value=0)
    common=counts[(counts.near>0)&(counts.far>0)]
    support=common.groupby("species").sum()
    supported=support[(support.near>=MIN_PER_BAND)&(support.far>=MIN_PER_BAND)]
    q=t.set_index(["species","month"]).loc[common.index].reset_index()
    q=q[q.species.isin(supported.index)]
    cols=list(KINDS)+[k+"_opportunity" for k in KINDS]+["distance_km"]
    # Every band and matched calendar month has equal weight; all species equal.
    means=q.groupby(["species","month","band"])[cols].mean().groupby(["species","band"]).mean().unstack("band")
    r=pd.DataFrame(index=means.index)
    for k in KINDS:
        for band in ("near","far"):
            r[k+"_"+band]=means[k,band]
            r[k+"_A_"+band]=means[k+"_opportunity",band]
            r["distance_"+band]=means["distance_km",band]
        r[k+"_difference"]=r[k+"_far"]-r[k+"_near"]
        r[k+"_total_A"]=(r[k+"_A_near"]+r[k+"_A_far"])/2
    r["common_normalized_support"]=np.logical_and.reduce([r[k+"_total_A"].ge(FLOOR) for k in KINDS])
    for k in KINDS:
        valid=r.common_normalized_support
        z=r.loc[valid]
        r.loc[valid,k+"_excess"]=[excess(cn,cf,an,af) for cn,cf,an,af in zip(z[k+"_near"],z[k+"_far"],z[k+"_A_near"],z[k+"_A_far"])]
        r.loc[valid,k+"_far_opportunity_share"]=z[k+"_A_far"]/(z[k+"_A_near"]+z[k+"_A_far"])
    r["genus"]=r.index.to_series().str.split().str[0]
    r["near_pairs"]=supported.near;r["far_pairs"]=supported.far
    r["matched_months"]=common.groupby("species").size().reindex(r.index)
    e=r[r.common_normalized_support]
    res={"parent_species":int(t.species.nunique()),"parent_pairs":len(t),
         "species_any_matched_distance_month":len(support),"species_both_bands":len(r),"genera_both_bands":int(r.genus.nunique()),
         "matched_month_instances":int(r.matched_months.sum()),"matched_pair_instances":len(q),
         "normalized_common_species":len(e),"normalized_common_genera":int(e.genus.nunique()),
         "descriptive_mean_distance_km":{b:float(r["distance_"+b].mean()) for b in ("near","far")},
         "effects":{}}
    for k in KINDS:
        res["effects"][k]={"near_mean":float(r[k+"_near"].mean()),"far_mean":float(r[k+"_far"].mean()),
             "absolute_difference":bootstrap(r,k+"_difference"),"relative_excess":bootstrap(e,k+"_excess")}
        if len(e):
            res["effects"][k]["normalized_panel_descriptive"]={v:float(e[k+"_"+v].mean()) for v in ("near","far","A_near","A_far","far_opportunity_share")}
    return r,res

def selftest():
    assert abs(excess(.2,.8,1.,4.))<1e-15
    assert np.isclose(excess(0.,1.,1.,1.),.25)
    assert np.isclose(excess(1.,0.,1.,1.),-.25)
    print("FCP_DISTANCE_RECURRENCE_SELFTEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ("photos","parent","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();selftest()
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
    rows=[]
    for sp,g in obs[obs.species.isin(old.species)].groupby("species",sort=True):
        r=parent_pairs(g);r["species"]=sp;rows.append(r)
    t=pd.concat(rows,ignore_index=True)
    assert len(t)==len(old) and not t.duplicated(KEYS).any()
    j=t.merge(old,on=KEYS,validate="one_to_one",suffixes=("","_old"))
    assert len(j)==len(old)
    err=max(float(np.max(np.abs(j[k]-j[k+"_old"]))) for k in (*KINDS,"weight"))
    assert err<1e-10
    r,results=summarize(t)
    # Two already computed output-only absolute contrasts must reproduce exactly.
    assert len(r)==377 and r.genus.nunique()==250
    assert abs(results["effects"]["categorical"]["absolute_difference"]["estimate"]-.01654865680272775)<1e-12
    assert abs(results["effects"]["continuous"]["absolute_difference"]["estimate"]-.008739242631912123)<1e-12
    results.update(stage="Distance allocation of temporal geographic colour recurrence",
        source_photo_sha256=PHOTO_SHA,parent_zip_sha256=PARENT,parent_pair_max_error=err,
        distance_cutoff_km=DISTANCE,min_pairs_each=MIN_PER_BAND,common_total_opportunity_floor=FLOOR,
        scope="Replay fixed 1332-species and 10647-pair temporal graph. WGS84 geodesic distance of equal-area cell centroids (not exact plant separations). Same species and calendar months containing both <=250km and >250km pairs, >=3 per band across matched months. Equal pairs within band/month, equal months, equal species. Absolute far-minus-near C contrasts on colour-blind support. Relative excess E=[Cf - Af/(An+Af)*(Cn+Cf)]/(An+Af) on common support requiring average of band opportunities >=.01 in each representation. This equals f(1-f)(Rf-Rn) where defined. Four fixed exploratory Bonferroni genus bootstrap intervals, not independent evidence. No causal selection, genetic persistence, distance threshold discovery, or monotonic distance law.")
    a.out.mkdir(parents=True,exist_ok=True);r.reset_index().to_csv(a.out/"distance_recurrence_species.csv",index=False)
    t.to_csv(a.out/"parent_pair_opportunity.csv",index=False)
    (a.out/"results.json").write_text(json.dumps(results,indent=2,allow_nan=False)+"\n")
    print("FCP_DISTANCE_RECURRENCE_COMPLETE",json.dumps(results,allow_nan=False),flush=True)
if __name__=="__main__":main()
