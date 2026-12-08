#!/usr/bin/env python3
"""Fixed-parent spatial leverage diagnostic for chronological colour recurrence."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from fcp_geographic_colour_persistence_20261206 import (
    load_original,all_coords_ok,xy,PHOTO_LABELS,FRACTIONS,CAT,PAL,COLS,
    contrasts,year_split,sha,PHOTO_SHA,MIN_CELLS,MIN_PAIRS
)
PARENT_TAXA=1332
OUTCOMES=["categorical","continuous"]
SCALES=[20,5] # 100 km base cells: primary 2000 km, sensitivity 500 km

def parent_pairs(g,old):
    cut=year_split(g)
    assert cut==int(old.cut_year)
    g=g.copy()
    g["era"]=(g.year>cut).astype(int)
    year=g.groupby(["ix","iy","month","era","year"],sort=True)[COLS].mean().reset_index()
    a=year.groupby(["ix","iy","month","era"],sort=True)[COLS].mean().reset_index()
    j=a.loc[a.era.eq(0)].drop(columns="era").merge(
        a.loc[a.era.eq(1)].drop(columns="era"),on=["ix","iy","month"],
        suffixes=("_early","_late"),validate="one_to_one")
    groups=[(mo,h) for mo,h in j.groupby("month",sort=True) if len(h)>=2]
    assert len(groups)==int(old.months_with_pairs)
    assert len(j)==int(old.matched_cell_months)
    rows=[];components=[]
    for mo,h in groups:
        u,v=np.triu_indices(len(h),1)
        z=[contrasts(h[[k+"_early" for k in cols]].to_numpy(float),
                     h[[k+"_late" for k in cols]].to_numpy(float)) for cols in [CAT,PAL]]
        components.append(np.column_stack(z).mean(axis=0))
        xx=h.ix.to_numpy(int);yy=h.iy.to_numpy(int)
        rows.append(pd.DataFrame({"month":int(mo),"x1":xx[u],"y1":yy[u],"x2":xx[v],"y2":yy[v],
            "categorical":z[0][:,0],"continuous":z[1][:,0],
            "weight":1/(len(groups)*len(u))}))
    p=pd.concat(rows,ignore_index=True)
    assert len(p)==int(old.pairs_descriptive)
    actual=np.stack(components).mean(0)
    names=[f"{k}_{s}" for k in OUTCOMES for s in ["cross","early_sq","late_sq","white_cross","other_cross"]]
    target=np.array([old[k] for k in names],float)
    err=float(np.max(np.abs(actual-target)))
    assert err<1e-10
    assert np.isclose(p.weight.sum(),1)
    return p,err

def retained_mean(p):
    if len(p)<MIN_PAIRS:return None
    xy1=p[["x1","y1"]].to_numpy(int)
    xy2=p[["x2","y2"]].to_numpy(int)
    if len(np.unique(np.concatenate([xy1,xy2]),axis=0))<MIN_CELLS:return None
    return p.groupby("month")[OUTCOMES].mean().mean().to_numpy(float)

def block_id(x,y,s):
    return (int(x)//s,int(y)//s)

def deletion(p,parents,s):
    keys=sorted(set(p.species))
    assert len(keys)==PARENT_TAXA
    old=parents.loc[keys,[k+"_cross" for k in OUTCOMES]].to_numpy(float)
    oldmap=dict(zip(keys,old))
    oldsum=old.sum(0)
    pairval=p[OUTCOMES].to_numpy(float)
    w=p.weight.to_numpy(float)
    # Whole block membership includes either endpoint; count a pair once.
    a=[block_id(x,y,s) for x,y in zip(p.x1,p.y1)]
    b=[block_id(x,y,s) for x,y in zip(p.x2,p.y2)]
    affected={}
    for i,(u,v) in enumerate(zip(a,b)):
        affected.setdefault(u,[]).append(i)
        if u!=v:affected.setdefault(v,[]).append(i)
    bysp={sp:h for sp,h in p.groupby("species",sort=False)}
    rows=[]
    for key,idx in sorted(affected.items()):
        idx=np.array(idx,int)
        removed=(pairval[idx]*w[idx,None]).sum(0)
        fixed=(oldsum-removed)/len(keys)
        # Recompute with original era split and remaining months/pairs only.
        # Unaffected taxa retain their exact original estimate.
        changed=p.iloc[idx]
        total=oldsum.copy();lost=0;kept=0
        for sp,r in changed.groupby("species",sort=False):
            total-=oldmap[sp]
            rem=bysp[sp].drop(index=r.index)
            m=retained_mean(rem)
            if m is None:lost+=1
            else:total+=m;kept+=1
        n=len(keys)-lost
        assert len(changed.species.unique())==kept+lost
        assert n>0
        z=total/n
        rows.append({"scale_km":100*s,"block_x":key[0],"block_y":key[1],"removed_pairs":len(idx),
                     "affected_taxa":kept+lost,"lost_taxa":lost,"retained_taxa":n,
                     "removed_weighted_pair_mass":float(w[idx].sum()/len(keys)),
                     "fixed_categorical":float(fixed[0]),"fixed_continuous":float(fixed[1]),
                     "renormalized_categorical":float(z[0]),"renormalized_continuous":float(z[1])})
    r=pd.DataFrame(rows)
    out={"blocks":len(r),"max_affected_taxa":int(r.affected_taxa.max()),
         "min_retained_taxa":int(r.retained_taxa.min()),"max_removed_pair_mass":float(r.removed_weighted_pair_mass.max()),
         "effects":{}}
    for j,k in enumerate(OUTCOMES):
        d={"full":float(oldsum[j]/len(keys))}
        for variant in ["fixed","renormalized"]:
            v=r[variant+"_"+k]
            lo=r.loc[v.idxmin()]
            d[variant]={"min":float(v.min()),"max":float(v.max()),"positive_blocks":int((v>0).sum()),
                "minimum_at":[int(lo.block_x),int(lo.block_y)],"minimum_retained_taxa":int(lo.retained_taxa)}
        out["effects"][k]=d
    return r,out

def selftest():
    assert block_id(-1,-20,20)==(-1,-1)
    q=pd.DataFrame({"month":[1,1,1],"x1":[0,0,1],"y1":[0,0,0],"x2":[1,2,2],"y2":[0,0,0],
                    "categorical":[1.,2.,3.],"continuous":[.1,.2,.3]})
    assert np.allclose(retained_mean(q),[2,.2])
    assert retained_mean(q.iloc[:2]) is None
    print("FCP_PERSISTENCE_GEOGRAPHIC_LEVERAGE_SELFTEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ("photos","parent","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);selftest()
    assert sha(a.photos)==PHOTO_SHA
    prev=pd.read_csv(a.parent/"species_persistence.csv")
    prev=prev.loc[prev.eligible].set_index("species")
    assert len(prev)==PARENT_TAXA and prev.genus.nunique()==680
    raw,d=load_original(a.photos)
    names=raw[["inat_taxon_id","species"]].drop_duplicates()
    assert len(names)==4475 and names.species.is_unique
    q=d.loc[all_coords_ok(d)&d.latitude.abs().lt(86)&d.longitude.lt(180)&d.date.notna()&d.observation_id.notna()].copy()
    q["year"]=q.date.dt.year.astype(int);q["month"]=q.date.dt.month.astype(int)
    xx,yy=xy(q.latitude,q.longitude);q["ix"]=np.floor(xx/100000).astype(int);q["iy"]=np.floor(yy/100000).astype(int)
    for k,label in zip(CAT,PHOTO_LABELS):q[k]=q.morph.eq(label).astype(float)
    for i,k in enumerate(PAL):q[k]=np.sqrt(np.array([x[i] for x in q.palette_norm9]))
    key=["inat_taxon_id","species","year","month","ix","iy"]
    distinct=q[["observation_id"]+key].drop_duplicates()
    conflict=distinct.groupby("observation_id").size()
    bad=conflict[conflict.gt(1)].index
    q=q.loc[~q.observation_id.isin(bad)].copy()
    obs=q.groupby(["observation_id"]+key,sort=True)[COLS].mean().reset_index()
    assert len(obs)==227107 and obs.observation_id.is_unique
    rows=[];err=0.
    for sp,g in obs.loc[obs.species.isin(prev.index)].groupby("species",sort=True):
        a1,e=parent_pairs(g,prev.loc[sp]);a1["species"]=sp;rows.append(a1);err=max(err,e)
    pairs=pd.concat(rows,ignore_index=True)
    assert len(pairs)==10647 and pairs.species.nunique()==PARENT_TAXA
    rec=[];out={}
    for s in SCALES:
        r,o=deletion(pairs,prev,s);rec.append(r);out[str(100*s)]=o
    pd.concat(rec,ignore_index=True).to_csv(a.out/"block_deletion.csv",index=False)
    pairs.to_csv(a.out/"parent_pairs.csv",index=False)
    j={"stage":"Geographic leverage of cross-era colour recurrence",
       "photo_sha256":PHOTO_SHA,"parent_species_ledger_sha256":sha(a.parent/"species_persistence.csv"),
       "parent_taxa_reproduced":PARENT_TAXA,"parent_genera":680,"parent_pairs_descriptive":len(pairs),
       "parent_max_absolute_error":err,"deletion":out,
       "scope":"Exact parent replay. Delete both endpoints' incident pairs for each occupied fixed equal-area block; primary 2000 km, sensitivity 500 km. Fixed-weight contribution deletion retains original species/month/pair weights with removed pairs contributing zero. Renormalized deletion retains original chronological cutoff, recomputes mean over remaining pairs/months, and removes taxa that fail original >=3 distinct matched cells and >=3 pairs. No new eligibility tuning. Descriptive leverage, not independent spatial replicates, a confidence interval, or a spatially corrected significance test. Overlapping species/regions, changing geographic sample, persistent site/observer biases, genetic and causal ambiguity remain."}
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_PERSISTENCE_GEOGRAPHIC_LEVERAGE_COMPLETE",json.dumps(j,allow_nan=False),flush=True)

if __name__=="__main__":main()
