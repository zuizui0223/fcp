#!/usr/bin/env python3
"""Common-slope interannual temperature association on repeated local seasonal units.

Do not loosen the prior per-species slope gate or reinterpret its null result.
Estimate a different, pooled common coefficient using all identifiable
within-species cell-month/year contrasts, without dividing by near-zero
species-specific exposure variation. Species have equal total unit weight;
their information about the common slope still varies.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import norm
from fcp4475_interannual_temperature_20261130 import (
    SOURCE_SHA,TOTAL_ROWS,TOTAL_TAXA,CLASSIFIABLE_ROWS,PHOTO_YEARS,BASE_YEARS,
    load_original,all_coords_ok,sample_noaa,digest,one as previous_one
)
NOAA_SHA="8dbe8e8ce86729f56a2234dec7420b94aecba804aa7df599c8fea68ade70802b"
NOAA_ARTIFACT=15390604259
NOAA_ZIP_SHA="0b3ad527a5e59a1d070f2a3d6b4486aa37819c2013a58f6f89dcaa9f28a0c233"
SEED=20261201
BOOT=3999
OUTCOMES=("label_white","palette_white")
INFO_EPS=1e-10
BLOCK_DEG=10

def residualize(x,y,groups,years):
    Z=np.column_stack([pd.get_dummies(groups,dtype=float).to_numpy(),
                       pd.get_dummies(years,dtype=float).to_numpy()])
    A=np.column_stack([x,y])
    coef,_,rank,_=np.linalg.lstsq(Z,A,rcond=1e-9)
    R=A-Z@coef
    assert np.isfinite(R).all()
    assert np.max(np.abs(Z.T@R))<1e-7
    return R,int(rank)

def prepare(g,tid,genus):
    rec={"climate_photos":len(g),"units_all":0,"repeated_units":0,"repeated_photos":0,
         "cell_month_groups":0,"residual_df":0,"information":0.,
         "status":"no_repeated_cell_month"}
    if not len(g):return rec,None
    cols=["latcell","loncell","obs_month","obs_year"]
    u=g.groupby(cols,sort=True).agg(label_white=("label_white","mean"),
          palette_white=("palette_white","mean"),anomaly_C=("anomaly_C","first"),
          photos=("label_white","size")).reset_index()
    rec["units_all"]=len(u)
    u=u.loc[u.groupby(cols[:3]).obs_year.transform("nunique")>=2].reset_index(drop=True)
    if not len(u):return rec,None
    groups=u.groupby(cols[:3]).ngroup().to_numpy()
    rec.update(repeated_units=len(u),repeated_photos=int(u.photos.sum()),
               cell_month_groups=int(len(np.unique(groups))))
    x=u.anomaly_C.to_numpy(float)
    y=u[list(OUTCOMES)].to_numpy(float)
    R,rank=residualize(x,y,groups,u.obs_year.to_numpy())
    df=len(u)-rank
    info=float(np.mean(R[:,0]**2))
    rec.update(residual_df=df,information=info,
               residual_anomaly_sd_C=float(np.sqrt(info)))
    if df<1 or info<=INFO_EPS:
        rec["status"]="no_identifiable_anomaly_after_fixed_effects"
        return rec,None
    rec["status"]="contributes"
    # All units of an informative species sum to one unit weight.
    # Species with greater residual exposure variance therefore contribute
    # more information, not a larger arbitrary sampling weight.
    q=pd.DataFrame({"inat_taxon_id":tid,"genus":genus,
                    "block":(u.latcell.to_numpy(int)//20)*36+u.loncell.to_numpy(int)//20,
                    "w":1/len(u),"x":R[:,0],"y_label":R[:,1],"y_palette":R[:,2]})
    return rec,q

def summary(q,seed):
    if len(q)==0:return {"status":"no_identifiable_units"}
    G=q.genus.nunique();B=q.block.nunique();N=q.inat_taxon_id.nunique()
    if G<30 or B<20:return {"status":"insufficient_clusters","species":int(N),"genera":int(G),"blocks":int(B)}
    x=q.x.to_numpy(float);w=q.w.to_numpy(float)
    y=q[["y_label","y_palette"]].to_numpy(float)
    info=w*x*x
    numer=w[:,None]*x[:,None]*y
    den=float(info.sum());beta=numer.sum(axis=0)/den
    # Genus resampling preserves all local repeated units of its species.
    codes,_=pd.factorize(q.genus,sort=True)
    S=np.zeros((G,3))
    np.add.at(S,codes,np.column_stack([info,numer]))
    rng=np.random.default_rng(seed)
    draws=[]
    for _ in range(BOOT):
        k=np.bincount(rng.integers(G,size=G),minlength=G)
        a=k@S
        if a[0]>INFO_EPS:draws.append(a[1:]/a[0])
    assert len(draws)==BOOT
    bs=np.asarray(draws)
    ci=np.quantile(bs,[.025,.975],axis=0)
    fam=np.quantile(bs,[.0125,.9875],axis=0)
    # Two-way cluster sandwich sensitivity: genus and 10-degree spatial
    # blocks (all years together). Intersections prevent double counting.
    # Finite-cluster correction per partition. Not a full spatial GP.
    score=w[:,None]*x[:,None]*(y-x[:,None]*beta)
    u=q[["genus","block"]].copy()
    u[["s0","s1"]]=score
    def meat(keys):
        z=u.groupby(keys,sort=False)[["s0","s1"]].sum().to_numpy(float)
        K=len(z)
        return (z*z).sum(axis=0)*K/(K-1)
    vg=meat("genus")/den**2
    vb=meat("block")/den**2
    vi=meat(["genus","block"])/den**2
    v2=vg+vb-vi
    crit=float(norm.ppf(1-.05/4))
    share=q.assign(info=info).groupby("inat_taxon_id").info.sum().to_numpy()/den
    effective=float(1/(share@share))
    top10=float(np.sort(share)[-10:].sum())
    effects={}
    for j,k in enumerate(OUTCOMES):
        se2=float(np.sqrt(v2[j])) if v2[j]>=0 else None
        effects[k]={"common_slope_per_C":float(beta[j]),"genus_ci95":ci[:,j].tolist(),
                    "genus_bonferroni2_approx95":fam[:,j].tolist(),
                    "genus_sandwich_se":float(np.sqrt(vg[j])),
                    "spatial_block_sandwich_se":float(np.sqrt(vb[j])),
                    "two_way_cluster_se":se2,
                    "two_way_bonferroni2_approx95":None if se2 is None else
                        [float(beta[j]-crit*se2),float(beta[j]+crit*se2)]}
    return {"status":"estimable","species":int(N),"genera":int(G),"blocks":int(B),"units":len(q),
            "total_information":den,"information_effective_species":effective,
            "largest_species_information_share":float(share.max()),
            "top10_species_information_share":top10,"effects":effects}

def selftest():
    rng=np.random.default_rng(234)
    gr=np.repeat(np.arange(5),5);yr=np.tile(np.arange(5),5)
    x=rng.normal(size=len(gr));y=np.column_stack([2*x+gr+yr,-3*x+2*gr-yr])
    a,r=residualize(x,y,gr,yr)
    est=a[:,0]@a[:,1:]/(a[:,0]@a[:,0])
    assert r==9 and np.allclose(est,[2.,-3.])
    # A single repeated cell-month has no anomaly information once species
    # year fixed effects are removed. It must not count as an identified slope.
    a,r=residualize(np.array([1.,3.]),np.array([[0.,.2],[1.,.5]]),[0,0],[1,2])
    assert r==2 and np.max(np.abs(a))<1e-12
    print("FCP_POOLED_INTERANNUAL_SELFTEST_PASS")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("photos","noaa","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();selftest()
    if a.self_test:return
    assert a.photos and a.noaa and a.out
    assert digest(a.noaa)==NOAA_SHA
    raw,cl=load_original(a.photos)
    assert len(raw)==TOTAL_ROWS and len(cl)==CLASSIFIABLE_ROWS
    cl=cl.loc[all_coords_ok(cl)&cl.date.notna().to_numpy()&cl.date.dt.year.between(*PHOTO_YEARS).to_numpy()].copy()
    assert len(cl)==199919
    cl,info=sample_noaa(a.noaa,cl)
    cl=cl.dropna(subset=["normal_C","prior_month_C","anomaly_C"]).copy()
    assert len(cl)==199575 and info["source_sha256"]==NOAA_SHA
    cl["label_white"]=cl.morph.eq("white").astype(float)
    cl["palette_white"]=cl.palette_norm9.map(lambda v:float(v[0]))
    groups={int(t):g for t,g in cl.groupby("inat_taxon_id",sort=False)}
    ledger=[];units=[]
    for tid,g in raw.groupby("inat_taxon_id",sort=True):
        tid=int(tid);species=str(g.species.iloc[0]);genus=species.split()[0]
        sub=groups.get(tid,cl.iloc[:0])
        prev=previous_one(sub)
        r,q=prepare(sub,tid,genus)
        strict=prev["temporal_status"]=="estimable"
        if strict:assert r["status"]=="contributes"
        ledger.append({"inat_taxon_id":tid,"species":species,"genus":genus,
                       "previous_strict_temporal":strict,**r})
        if q is not None:
            q["previous_strict_temporal"]=strict
            units.append(q)
    d=pd.DataFrame(ledger)
    assert len(d)==TOTAL_TAXA and d.climate_photos.sum()==199575
    assert d.previous_strict_temporal.sum()==58
    u=pd.concat(units,ignore_index=True)
    assert d.status.eq("contributes").sum()==u.inat_taxon_id.nunique()
    result={"source_taxa":TOTAL_TAXA,"source_photos":TOTAL_ROWS,"source_classified":CLASSIFIABLE_ROWS,
            "source_photo_sha256":SOURCE_SHA,"climate_complete_photos":199575,
            "noaa":info,"noaa_artifact_id":NOAA_ARTIFACT,"noaa_zip_sha256":NOAA_ZIP_SHA,
            "photo_years":PHOTO_YEARS,"baseline_years":BASE_YEARS,"bootstrap":BOOT,
            "primary_family":2,"spatial_cluster_degrees":BLOCK_DEG,
            "scope":"Exploratory pooled common-slope estimand, not the previous species-equal mean of individually estimable slopes. Fixed effects for species x cell x calendar month and species x year via exact per-species projection. Equal total repeated-unit weight for each informative species, information varies with residual anomaly variance. All nonzero-information species admitted without dividing by species-specific tiny variance. Primary two outcomes genus bootstrap; additional two-way genus/spatial-block sandwich sensitivity. Strict 58-species common-slope comparison descriptive. Gridded previous-month temperature, not individual exposure or direct plasticity; same photographs, no independent replication, no observer split.",
            "status_counts":d.status.value_counts().to_dict(),
            "all_repeated_units":int(d.repeated_units.sum()),"all_repeated_photos":int(d.repeated_photos.sum()),
            "informative_photos":int(d.loc[d.status.eq("contributes"),"repeated_photos"].sum()),
            "prior_strict_species":58,
            "primary_common_slope":summary(u,SEED),
            "previous_strict_common_slope_descriptive":summary(u[u.previous_strict_temporal],SEED+1)}
    a.out.mkdir(parents=True,exist_ok=True)
    d.to_csv(a.out/"species_pooled_temporal_information.csv.gz",index=False,compression={"method":"gzip","mtime":0})
    (a.out/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FCP_POOLED_INTERANNUAL_COMPLETE",json.dumps(result,allow_nan=False),flush=True)
if __name__=="__main__":main()
