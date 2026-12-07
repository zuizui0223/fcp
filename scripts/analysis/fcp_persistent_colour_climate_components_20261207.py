#!/usr/bin/env python3
"""Decompose cross-era colour alignment on exact parent support; exploratory."""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from fcp_geographic_colour_persistence_20261206 import (
    load_original,all_coords_ok,xy,PHOTO_LABELS,FRACTIONS,CAT,PAL,COLS,
    species_fit,year_split,sha,PHOTO_SHA
)
from fcp_full4475_hypothesis_census_20261021 import sample_climate,BIO_ARCHIVE_SHA

MIN_CELLS=6
MIN_RESID_DF=3
MIN_CLIMATE_SINGULAR=.10
MIN_TAXA=20
MIN_GENERA=10
BOOT=4999
SEED=20261207
CLIM=["BIO1","BIO5","BIO12","BIO14"]

def basis(x):
    if not x.size:return np.empty((len(x),0))
    u,s,_=np.linalg.svd(x,full_matrices=False)
    if not len(s) or s[0]==0:return np.empty((len(x),0))
    rank=int((s>s[0]*max(x.shape)*np.finfo(float).eps*10).sum())
    return u[:,:rank]

def unit_columns(x):
    n=np.linalg.norm(x,axis=0)
    return x/np.where(n>1e-12,n,1.)

def residual(q,x):
    return x-q@(q.T@x)

def projection(y,z,qg,qc):
    g1,g2=qg.T@y,qg.T@z
    c1,c2=qc.T@y,qc.T@z
    r1=residual(qc,residual(qg,y));r2=residual(qc,residual(qg,z))
    total=float(np.sum(y*z));geo=float(np.sum(g1*g2))
    climate=float(np.sum(c1*c2));remain=float(np.sum(r1*r2))
    assert np.isclose(total,geo+climate+remain,atol=1e-10)
    w=np.full(y.shape[1],-1/(y.shape[1]-1));w[0]=1;w/=np.linalg.norm(w)
    white=float((c1@w)@(c2@w))
    return dict(total=total,geographic=geo,climate=climate,remainder=remain,
                climate_white=white,climate_other=climate-white)

def decompose(g,parent):
    cut=year_split(g)
    assert cut==int(parent.cut_year)
    g=g.copy();g["era"]=(g.year>cut).astype(int)
    # Do not use incomplete species to alter the parent's cell-month inventory.
    if not np.isfinite(g[CLIM].to_numpy(float)).all():return {"status":"incomplete_climate"}
    g["thermal"]=(g.BIO1+g.BIO5)/2
    g["moisture"]=(np.log1p(g.BIO12)+np.log1p(g.BIO14))/2
    ks=COLS+["thermal","moisture"]
    year=g.groupby(["ix","iy","month","era","year"],sort=True)[ks].mean().reset_index()
    a=year.groupby(["ix","iy","month","era"],sort=True)[ks].mean().reset_index()
    j=a.loc[a.era.eq(0)].drop(columns="era").merge(
        a.loc[a.era.eq(1)].drop(columns="era"),on=["ix","iy","month"],suffixes=("_early","_late"),validate="one_to_one")
    groups=[h for _,h in j.groupby("month",sort=True) if len(h)>=2]
    assert len(groups)==int(parent.months_with_pairs)
    assert len(j)==int(parent.matched_cell_months)
    assert sum(len(h)*(len(h)-1)//2 for h in groups)==int(parent.pairs_descriptive)
    cells=set().union(*(set(zip(h.ix,h.iy)) for h in groups))
    assert len(cells)==int(parent.distinct_matched_cells)
    if len(cells)<MIN_CELLS:return {"status":"insufficient_distinct_cells"}
    # Pair identity: 0.5*mean_{i<j} (a_i-a_j)·(b_i-b_j)
    # = sum_i (a_i-mean(a))·(b_i-mean(b))/(n-1).
    # Use exact parent equal-month weights; retain all matched pairs implicitly.
    blocks=[]
    def center(x,w):return (x-x.mean(axis=0))*w
    for h in groups:
        w=1/np.sqrt(len(groups)*(len(h)-1))
        geo=h[["ix","iy"]].to_numpy(float)
        # Equal era weight on climate normals at the sampled locations; no
        # colour values enter these predictors. This is not yearly weather.
        cl=(h[["thermal_early","moisture_early"]].to_numpy(float)+
            h[["thermal_late","moisture_late"]].to_numpy(float))/2
        blocks.append([center(geo,w),center(cl,w),
            center(h[[k+"_early" for k in CAT]].to_numpy(float),w),
            center(h[[k+"_late" for k in CAT]].to_numpy(float),w),
            center(h[[k+"_early" for k in PAL]].to_numpy(float),w),
            center(h[[k+"_late" for k in PAL]].to_numpy(float),w)])
    geo,cl,ce,ca,pe,pa=[np.concatenate([b[k] for b in blocks],axis=0) for k in range(6)]
    assert np.isclose(np.sum(ce*ca),parent.categorical_cross,atol=1e-11)
    assert np.isclose(np.sum(pe*pa),parent.continuous_cross,atol=1e-11)
    qg=basis(unit_columns(geo))
    cr=residual(qg,unit_columns(cl))
    _,sv,_=np.linalg.svd(cr,full_matrices=False)
    if len(sv)<2 or sv[-1]<MIN_CLIMATE_SINGULAR:return {"status":"insufficient_climate_rank_or_residual_variation"}
    qc=basis(cr)
    df=sum(len(h)-1 for h in groups)-qg.shape[1]-qc.shape[1]
    if df<MIN_RESID_DF:return {"status":"insufficient_residual_contrast_df"}
    assert qc.shape[1]==2 and np.allclose(qg.T@qc,0,atol=1e-10)
    result={"status":"estimable","cells":len(cells),"cell_months":len(geo),"residual_contrast_df":df,
            "geo_rank":qg.shape[1],"climate_min_singular":float(sv[-1])}
    for k,y,z in [("categorical",ce,ca),("continuous",pe,pa)]:
        result.update({k+"_"+s:v for s,v in projection(y,z,qg,qc).items()})
    return result

def selftest():
    rng=np.random.default_rng(17)
    q,_=np.linalg.qr(rng.normal(size=(9,4)))
    geo=q[:,:2];cl=q[:,2:]
    y=rng.normal(size=(9,4));z=rng.normal(size=(9,4))
    p=projection(y,z,geo,cl)
    assert np.isclose(p["total"],p["geographic"]+p["climate"]+p["remainder"])
    x=cl@rng.normal(size=(2,4))
    p=projection(x,x,geo,cl)
    assert np.isclose(p["climate"],np.sum(x*x)) and abs(p["remainder"])<1e-10
    a=rng.normal(size=(6,4));b=rng.normal(size=(6,4));u,v=np.triu_indices(len(a),1)
    assert np.isclose(.5*np.mean(np.sum((a[u]-a[v])*(b[u]-b[v]),axis=1)),
                      np.sum((a-a.mean(0))*(b-b.mean(0)))/(len(a)-1))
    print("FCP_PERSISTENT_CLIMATE_COMPONENTS_SELFTEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ("photos","climate","parent","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);selftest()
    assert sha(a.photos)==PHOTO_SHA and sha(a.climate)==BIO_ARCHIVE_SHA
    prev=pd.read_csv(a.parent/"species_persistence.csv")
    prev=prev.loc[prev.eligible].set_index("species")
    assert len(prev)==1332 and prev.genus.nunique()==680 and int(prev.pairs_descriptive.sum())==10647
    raw,d=load_original(a.photos)
    names=raw[["inat_taxon_id","species"]].drop_duplicates()
    q=d.loc[all_coords_ok(d)&d.latitude.abs().lt(86)&d.longitude.lt(180)&d.date.notna()&d.observation_id.notna()].copy()
    q["year"]=q.date.dt.year.astype(int);q["month"]=q.date.dt.month.astype(int)
    xx,yy=xy(q.latitude,q.longitude)
    q["ix"]=np.floor(xx/100000).astype(int);q["iy"]=np.floor(yy/100000).astype(int)
    for k,label in zip(CAT,PHOTO_LABELS):q[k]=q.morph.eq(label).astype(float)
    for i,k in enumerate(PAL):q[k]=np.sqrt(np.array([x[i] for x in q.palette_norm9]))
    key=["inat_taxon_id","species","year","month","ix","iy"]
    distinct=q[["observation_id"]+key].drop_duplicates()
    conflict=distinct.groupby("observation_id").size()
    bad=conflict[conflict.gt(1)].index
    q=q.loc[~q.observation_id.isin(bad)].copy()
    q=sample_climate(q,a.climate)
    obs=q.groupby(["observation_id"]+key,sort=True)[COLS+CLIM].mean().reset_index()
    assert len(obs)==227107 and obs.observation_id.is_unique
    rows=[];err=0.;check_n=0
    for sp,g in obs.loc[obs.species.isin(prev.index)].groupby("species",sort=True):
        old=prev.loc[sp];new=species_fit(g)
        assert new is not None and new["eligible"]
        for k in ["cut_year","early_years","late_years","matched_cell_months","months_with_pairs","distinct_matched_cells","pairs_descriptive"]:
            assert new[k]==old[k],(sp,k,new[k],old[k])
        for k in ("categorical","continuous"):
            for s in ("cross","early_sq","late_sq","white_cross","other_cross"):
                c=k+"_"+s;e=abs(new[c]-float(old[c]));err=max(err,e)
                assert e<1e-10,(sp,c,e)
        check_n+=1
        rows.append({"species":sp,"genus":sp.split()[0]}|decompose(g,old))
    assert check_n==1332
    r=pd.DataFrame(rows);e=r.loc[r.status.eq("estimable")].copy()
    n=len(e);ng=int(e.genus.nunique());ok=n>=MIN_TAXA and ng>=MIN_GENERA
    result={"status":"estimable_exploratory" if ok else "insufficient_multitaxon_support",
        "taxa":n,"genera":ng,"parent_reproduced_taxa":check_n,"parent_max_absolute_error":err,
        "eligibility_counts":{str(k):int(v) for k,v in r.status.value_counts().items()},"effects":{}}
    for k in ("categorical","continuous"):
        keys=["total","geographic","climate","remainder","climate_white","climate_other"]
        means={s:float(e[k+"_"+s].mean()) if n else None for s in keys}
        v=e[k+"_climate"].to_numpy(float) if n else np.array([])
        z=means|{"positive_climate":int((v>0).sum()),"negative_climate":int((v<0).sum()),
            "zero_climate":int((v==0).sum()),"climate_family2_interval":None}
        if ok:
            groups=[h[k+"_climate"].to_numpy(float) for _,h in e.groupby("genus",sort=True)]
            rng=np.random.default_rng(SEED)
            draw=[np.concatenate([groups[i] for i in rng.integers(len(groups),size=len(groups))]).mean() for _ in range(BOOT)]
            z["climate_family2_interval"]=np.quantile(draw,[.0125,.9875]).tolist()
        result["effects"][k]=z
    cover=names.merge(r[["species","status"]],on="species",how="left",validate="one_to_one")
    cover["status"]=cover.status.fillna("not_parent_eligible")
    assert len(cover)==4475 and int(cover.status.eq("estimable").sum())==n
    r.to_csv(a.out/"species_components.csv",index=False)
    cover.to_csv(a.out/"species_coverage_4475.csv",index=False)
    j={"stage":"Cross-era geographic colour alignment: joint climate component beyond linear geographic gradients",
       "photo_sha256":PHOTO_SHA,"climate_sha256":BIO_ARCHIVE_SHA,
       "parent_species_ledger_sha256":sha(a.parent/"species_persistence.csv"),"result":result,
       "scope":"Exact parent 1332 taxa; equal calendar-month and pair weights reconstructed in cell-month contrast space. Joint thermal (mean BIO1/BIO5) and moisture (mean log1p BIO12/BIO14) normals at sampled locations, averaged across eras and observed years; residualize against centered equal-area grid x/y. Orthogonal cross-era dot-product components geographic, joint climate, remainder. At least 6 distinct cells, two residual climate singular values >=.10 after column normalization, >=3 residual cell-month contrast df, no missing climate in parent species observations. Two genus-bootstrap family intervals for joint climate only; other components and white-axis components descriptive. Not annual weather, causality, variance explained, inherited morphs, genetic drift or selection. Shared geographic and observer errors remain. No threshold tuning or manuscript change."}
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_PERSISTENT_CLIMATE_COMPONENTS_COMPLETE",json.dumps(j,allow_nan=False),flush=True)

if __name__=="__main__":main()
