#!/usr/bin/env python3
"""Distinguish eligibility differences from colour representation in axis recurrence."""
import argparse,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from fcp_axis_realization_recurrence_20261210 import (
    components,axis_fields,BASE_KEYS,EXTRA_KEYS,FLOOR,MIN_TAXA,MIN_GENERA
)
from fcp_geographic_colour_persistence_20261206 import (
    load_original,all_coords_ok,xy,PHOTO_LABELS,FRACTIONS,CAT,PAL,year_split,sha,PHOTO_SHA
)
OLD_ZIP_SHA="beb837bd24a81bf90968f6bab2ad989677b4a172ef9c5c5e3e3ef89cd5e2c3ae"
SOFT9=["s9_"+k for k in FRACTIONS]
SOFT4=["s4_"+k for k in PHOTO_LABELS]
GROUPS=((0,),(1,2,8),(3,4,5),(6,7))
SPACES={"categorical":CAT,"soft4":SOFT4,"soft9":SOFT9,"continuous":PAL}
COLS=sum(SPACES.values(),[])
BOOT=4999
SEED=20261211

def grouped(p):
    assert p.shape[1]==9
    assert np.allclose(p.sum(1),1,atol=1e-12)
    return np.column_stack([p[:,list(g)].sum(1) for g in GROUPS])

def paired_summary(t,columns,comparisons,seed,interval):
    n=len(t);ng=int(t.genus.nunique())
    res={"taxa":n,"genera":ng,"means":{k:float(t[k].mean()) if n else None for k in columns},
         "status":"estimable_exploratory" if n>=MIN_TAXA and ng>=MIN_GENERA else "insufficient_common_support",
         "contrasts":{}}
    if res["status"]!="estimable_exploratory":return res
    groups=list(t.groupby("genus",sort=True))
    rng=np.random.default_rng(seed)
    ix=rng.integers(0,len(groups),size=(BOOT,len(groups)))
    sizes=np.array([len(h) for _,h in groups]);den=sizes[ix].sum(1)
    for k,a,b in comparisons:
        v=t[a]-t[b]
        sums=np.array([(h[a]-h[b]).sum() for _,h in groups])
        draws=sums[ix].sum(1)/den
        res["contrasts"][k]={"estimate":float(v.mean()),"interval":np.quantile(draws,interval).tolist(),
            "positive":int((v>1e-12).sum()),"negative":int((v< -1e-12).sum()),"near_zero":int((v.abs()<=1e-12).sum())}
    return res

def species_fit(g):
    cut=year_split(g);assert cut is not None
    g=g.copy();g["era"]=(g.year>cut).astype(int)
    a=g.groupby(["ix","iy","month","era","year"],sort=True)[COLS].mean().reset_index()
    a=a.groupby(["ix","iy","month","era"],sort=True)[COLS].mean().reset_index()
    j=a[a.era.eq(0)].drop(columns="era").merge(a[a.era.eq(1)].drop(columns="era"),on=["ix","iy","month"],suffixes=("_early","_late"),validate="one_to_one")
    cells=set();npairs=0;pieces=[]
    for _,h in j.groupby("month",sort=True):
        if len(h)<2:continue
        cells.update(zip(h.ix,h.iy));npairs+=len(h)*(len(h)-1)//2
        pieces.append(np.concatenate([components(h[[c+"_early" for c in cols]].to_numpy(float),h[[c+"_late" for c in cols]].to_numpy(float)).mean(0) for cols in SPACES.values()]))
    assert len(cells)>=3 and npairs>=3
    names=[f"{k}_{v}" for k in SPACES for v in BASE_KEYS+EXTRA_KEYS]
    vals=np.stack(pieces).mean(0);assert np.isfinite(vals).all()
    r={"matched_cell_months":len(j),"months_with_pairs":len(pieces),"distinct_matched_cells":len(cells),"pairs_descriptive":npairs}|dict(zip(names,map(float,vals)))
    for k in SPACES:r.update(axis_fields(r,k))
    return r

def main():
    p=argparse.ArgumentParser()
    for k in ("photos","parent","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args()
    assert sha(a.photos)==PHOTO_SHA and sha(a.parent)==OLD_ZIP_SHA
    with zipfile.ZipFile(a.parent) as z:
        assert z.testzip() is None
        old=pd.read_csv(z.open("species_axis_recurrence.csv")).set_index("species")
    assert len(old)==1332 and old.genus.nunique()==680 and int(old.pairs_descriptive.sum())==10647
    oldcommon=old[old.categorical_both_axes_supported & old.continuous_both_axes_supported]
    c="categorical_relative_difference";f="continuous_relative_difference"
    cc=paired_summary(oldcommon,[c,f],[("hard4_minus_sqrt9",c,f)],SEED,[.025,.975])
    assert cc["taxa"]==676 and cc["genera"]==405
    assert abs(cc["contrasts"]["hard4_minus_sqrt9"]["estimate"]-.01658196496153837)<1e-12
    assert np.allclose(cc["contrasts"]["hard4_minus_sqrt9"]["interval"],[-.01612344863249824,.04806643513688623],atol=1e-12)
    raw,d=load_original(a.photos)
    assert len(raw)==447500 and len(d)==227107
    q=d.loc[all_coords_ok(d)&d.latitude.abs().lt(86)&d.longitude.lt(180)&d.date.notna()&d.observation_id.notna()].copy()
    q["year"]=q.date.dt.year.astype(int);q["month"]=q.date.dt.month.astype(int)
    xx,yy=xy(q.latitude,q.longitude)
    q["ix"]=np.floor(xx/100000).astype(int);q["iy"]=np.floor(yy/100000).astype(int)
    p9=np.stack(q.palette_norm9.to_numpy());p4=grouped(p9)
    assert tuple(PHOTO_LABELS)==("white","yellow_orange","red_pink","blue_purple")
    assert tuple(FRACTIONS)==tuple("flower_fraction_"+k for k in ("white","yellow","orange","red","pink","magenta","purple","blue","bronze"))
    for k,label in zip(CAT,PHOTO_LABELS):q[k]=q.morph.eq(label).astype(float)
    for i,k in enumerate(PAL):q[k]=np.sqrt(p9[:,i])
    for i,k in enumerate(SOFT9):q[k]=p9[:,i]
    for i,k in enumerate(SOFT4):q[k]=p4[:,i]
    key=["inat_taxon_id","species","year","month","ix","iy"]
    distinct=q[["observation_id"]+key].drop_duplicates()
    conflict=distinct.groupby("observation_id").size()
    q=q[~q.observation_id.isin(conflict[conflict.gt(1)].index)]
    obs=q.groupby(["observation_id"]+key,sort=True)[COLS].mean().reset_index()
    assert obs.observation_id.is_unique and len(obs)==227107
    rows=[];err=0.
    for sp,g in obs[obs.species.isin(old.index)].groupby("species",sort=True):
        r=species_fit(g);prev=old.loc[sp]
        for k in ("matched_cell_months","months_with_pairs","distinct_matched_cells","pairs_descriptive"):assert r[k]==prev[k],(sp,k)
        for k in ("categorical","continuous"):
            for name in BASE_KEYS+EXTRA_KEYS+("white_opportunity","other_opportunity"):
                col=k+"_"+name
                e=abs(r[col]-float(prev[col]));err=max(err,e);assert e<1e-10,(sp,col,e)
            assert r[k+"_both_axes_supported"]==prev[k+"_both_axes_supported"],sp
            if r[k+"_both_axes_supported"]:
                assert abs(r[k+"_relative_difference"]-prev[k+"_relative_difference"])<1e-10
        # In the two linear simplex spaces, the same white-fraction differences
        # have the same white relative recurrence regardless of group aggregation.
        if r["soft4_white_opportunity"]>1e-10 and r["soft9_white_opportunity"]>1e-10:
            u=r["soft4_white_cross"]/r["soft4_white_opportunity"]
            v=r["soft9_white_cross"]/r["soft9_white_opportunity"]
            assert abs(u-v)<1e-9
        rows.append({"species":sp,"genus":sp.split()[0]}|r)
    t=pd.DataFrame(rows);assert len(t)==1332 and t.genus.nunique()==680
    support=np.logical_and.reduce([t[k+"_both_axes_supported"].to_numpy(bool) for k in SPACES])
    e=t[support].copy()
    keys=[k+"_relative_difference" for k in SPACES]
    pairs=[("hard4_minus_soft4",keys[0],keys[1]),("soft4_minus_soft9",keys[1],keys[2]),("soft9_minus_sqrt9",keys[2],keys[3])]
    ladder=paired_summary(e,keys,pairs,SEED+1,[.05/6,1-.05/6])
    ladder["all_representation_support"]={k:int(t[k+"_both_axes_supported"].sum()) for k in SPACES}
    ladder["axis_means_on_common_support"]={k:{ax:float(e[k+"_"+ax+"_relative"].mean()) if len(e) else None for ax in ("white","other")} for k in SPACES}
    ladder["scope"]="Common four-way opportunity support; three paired contrasts form an exploratory family. Only hard4 vs soft4 holds the group dimension and linear coordinates fixed. Soft4 vs soft9 groups chromatic colours while white linear relative recurrence is mathematically invariant. Soft9 vs sqrt9 changes transform. All effects may reflect assay, sampling or measurement variation, not identified biological processes."
    j={"stage":"Exact matched representation comparison and continuous-palette bridge","photo_sha256":PHOTO_SHA,"axis_parent_zip_sha256":OLD_ZIP_SHA,"parent_reproduced_taxa":len(t),"parent_max_absolute_error":err,
       "matched_two_representations":cc,"four_representation_ladder":ladder,"floor":FLOOR,"scope":"Same 1,332 species and original 100 km cell-month pairs, whole-year cutoff and weights. Four spaces: one-hot 4 labels; raw 4 grouped palette fractions; raw 9 palette fractions; square-root 9 palette fractions. All measured photos already classifiable. Opportunity gates unchanged, common four-way subset for ladder. Same-source exploratory; differences in significance are not evidence of differences, intervals containing zero not equivalence. No human assessment, reclassification, source-model tuning, inherited morph or selection inference."}
    a.out.mkdir(parents=True,exist_ok=True)
    t.to_csv(a.out/"representation_bridge_species.csv",index=False)
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_AXIS_REPRESENTATION_BRIDGE_COMPLETE",json.dumps(j,allow_nan=False),flush=True)
if __name__=="__main__":main()
