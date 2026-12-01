#!/usr/bin/env python3
"""Within-species photographic colour unusualness at sampled climatic margins.

Climate reference includes all 100 source photo locations where coordinates
and climate are complete, regardless of colour classification. Margin is
distance from sampled climate centroid, not a true range boundary or a
physiological niche limit. No observer partition.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from fcp4475_climate_landscape_organization_20261127 import (
    prepare_climate,BIO,SOURCE_SHA,BIO_ARCHIVE_SHA,TOTAL_ROWS,TOTAL_TAXA,
    CLASSIFIABLE_ROWS,PHOTO_LABELS,load_original,distance_km,
)
SEED=20261201
BOOT=3999
FAMILY=4
OUTCOMES=("categorical","continuous")
AXES=("thermal","moisture")
NAMES=[f"{y}_{k}" for y in OUTCOMES for k in AXES]

def margins(z):
    z=np.asarray(z,float)
    q=z-z.mean(axis=0)
    a=np.column_stack([np.sqrt(np.mean(q[:,:2]**2,axis=1)),
                       np.sqrt(np.mean(q[:,2:4]**2,axis=1))])
    sd=a.std(axis=0)
    if np.any(sd<=1e-8):return None
    return (a-a.mean(axis=0))/sd

def unusualness(labels,p):
    n=len(labels)
    assert n>=2 and (labels>=0).all() and np.allclose(p.sum(axis=1),1)
    counts=np.bincount(labels,minlength=4)
    # Leave-one-out mean mismatch and mean squared Hellinger distance
    # to other eligible photographs, rather than a binary rare-morph label.
    cat=(n-counts[labels])/(n-1)
    r=np.sqrt(p)
    hell=1-(r@(r.sum(axis=0))-1)/(n-1)
    return np.column_stack([cat,np.clip(hell,0,1)])

def fit(A,Y,Z):
    B=np.column_stack([A,Y])
    c,_,rank,_=np.linalg.lstsq(Z,B,rcond=1e-9)
    R=B-Z@c
    x=R[:,:2];y=R[:,2:]
    df=len(x)-rank-2
    unique=[]
    for j in range(2):
        a=x[:,j];b=x[:,1-j];bb=float(b@b)
        v=a-b*float(a@b)/bb if bb>1e-12 else a
        unique.append(float(np.mean(v*v)))
    rec={"resid_df":int(df),"thermal_unique_var":unique[0],"moisture_unique_var":unique[1]}
    if df<10 or min(unique)<.05 or np.linalg.matrix_rank(x)!=2:
        return dict(rec,status="insufficient_unique_margin_support")
    beta=np.linalg.lstsq(x,y,rcond=None)[0]
    assert np.isfinite(beta).all()
    return dict(rec,status="estimable",**{f"{y}_{k}":float(beta[j,i])
        for i,y in enumerate(OUTCOMES) for j,k in enumerate(AXES)})

def one(e,c):
    out={"environment_n":len(e),"classifiable_n":len(c),"matched_n":0,
         "env_cells":0,"status":"insufficient_environment_support"}
    if len(e)<30:return out
    e=e.reset_index(drop=True)
    cell=np.column_stack([np.floor((90-e.latitude.to_numpy(float))*6),
                          np.floor((e.longitude.to_numpy(float)+180)*6)])
    out["env_cells"]=len(np.unique(cell,axis=0))
    if out["env_cells"]<5:return out
    z=e[["z"+k for k in BIO]].to_numpy(float)
    m=margins(z)
    if m is None:return dict(out,status="constant_sampled_margin")
    # Geographical centrality: mean distance to every other source
    # location. Define using the same colour-blind reference.
    n=len(e);i,j=np.triu_indices(n,1)
    km=distance_km(e.latitude.to_numpy(float),e.longitude.to_numpy(float),i,j)
    gd=np.zeros(n)
    np.add.at(gd,i,km);np.add.at(gd,j,km)
    gd=np.log1p(gd/(n-1))
    ref=e[["photo_id","latitude","longitude"]].copy()
    ref[["thermal_margin","moisture_margin"]]=m
    ref["geo_margin"]=gd
    ref[["z"+k for k in BIO]]=z
    g=c[["photo_id","date","morph","palette_norm9"]].merge(ref,on="photo_id",validate="one_to_one")
    g=g.loc[g.date.notna()].reset_index(drop=True)
    out["matched_n"]=len(g)
    if len(g)<30:return dict(out,status="insufficient_matched_photos")
    # Colour unusualness measured against all other matched colour records.
    labels=pd.Categorical(g.morph,categories=PHOTO_LABELS).codes
    Y=unusualness(labels,np.stack(g.palette_norm9.to_numpy()))
    out["repeated5"]=bool((np.bincount(labels,minlength=4)>=5).sum()>=2)
    lat=np.deg2rad(g.latitude.to_numpy(float));lon=np.deg2rad(g.longitude.to_numpy(float))
    xyz=np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])
    Z=np.column_stack([pd.get_dummies(g.date.dt.month,dtype=float).to_numpy(),xyz,
                      g.geo_margin.to_numpy(float),g[["z"+k for k in BIO]].to_numpy(float)])
    # Scale nuisance columns for stable numerical rank (including constants).
    Z=(Z-Z.mean(axis=0))/np.where(Z.std(axis=0)>1e-10,Z.std(axis=0),1.)
    Z=np.column_stack([np.ones(len(g)),Z])
    A=g[["thermal_margin","moisture_margin"]].to_numpy(float)
    out.update(fit(A,Y,Z))
    return out

def summarize(d,seed):
    q=d.loc[d.status.eq("estimable")]
    n=len(q);G=q.genus.nunique()
    if n<50 or G<30:return {"status":"insufficient_species","n":n,"genera":int(G)}
    a=q[NAMES].to_numpy(float)
    codes,_=pd.factorize(q.genus,sort=True)
    sums=np.zeros((G,FAMILY));np.add.at(sums,codes,a)
    count=np.bincount(codes,minlength=G)
    rng=np.random.default_rng(seed);draws=[]
    for _ in range(BOOT):
        w=np.bincount(rng.integers(G,size=G),minlength=G)
        draws.append(w@sums/(w@count))
    bs=np.asarray(draws)
    ci=np.quantile(bs,[.025,.975],axis=0)
    fam=np.quantile(bs,[.025/FAMILY,1-.025/FAMILY],axis=0)
    return {"status":"estimable","n":n,"genera":int(G),"matched_photos":int(q.matched_n.sum()),
            "environment_reference_photos":int(q.environment_n.sum()),
            "effects":{k:{"mean_per_reference_margin_sd":float(a[:,i].mean()),
                          "median":float(np.median(a[:,i])),
                          "positive_fraction":float((a[:,i]>0).mean()),
                          "genus_ci95":ci[:,i].tolist(),"bonferroni4_approx95":fam[:,i].tolist()}
                       for i,k in enumerate(NAMES)}}

def selftest():
    l=np.array([0,0,1]);p=np.eye(9)[l]
    a=unusualness(l,p)
    assert np.allclose(a,np.array([[.5,.5],[.5,.5],[1.,1.]]))
    rng=np.random.default_rng(1);A=rng.normal(size=(100,2));Z=np.column_stack([np.ones(100),rng.normal(size=100)])
    Y=A@np.array([[.2,.3],[-.1,.4]])+Z@np.ones((2,2))
    q=fit(A,Y,Z)
    assert q["status"]=="estimable" and np.allclose([q[k] for k in NAMES],[.2,-.1,.3,.4])
    print("FCP_CLIMATE_MARGIN_SELFTEST_PASS")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("photos","worldclim-bio","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();selftest()
    if a.self_test:return
    assert a.photos and a.worldclim_bio and a.out
    raw,cl=load_original(a.photos)
    env,scales=prepare_climate(raw,a.worldclim_bio)
    assert len(env)==447446
    eg={int(t):g for t,g in env.groupby("inat_taxon_id",sort=False)}
    cg={int(t):g for t,g in cl.groupby("inat_taxon_id",sort=False)}
    rows=[]
    for tid,g in raw.groupby("inat_taxon_id",sort=True):
        tid=int(tid);s=str(g.species.iloc[0])
        rows.append(dict(inat_taxon_id=tid,species=s,genus=s.split()[0],
                         **one(eg.get(tid,env.iloc[:0]),cg.get(tid,cl.iloc[:0]))))
    d=pd.DataFrame(rows)
    assert len(d)==TOTAL_TAXA and d.environment_n.sum()==447446
    assert d.classifiable_n.sum()==CLASSIFIABLE_ROWS
    j={"source_photos":TOTAL_ROWS,"source_taxa":TOTAL_TAXA,"source_classified":CLASSIFIABLE_ROWS,
       "photo_sha256":SOURCE_SHA,"bio_sha256":BIO_ARCHIVE_SHA,"climate_scaling":scales,
       "bootstrap":BOOT,"primary_family":FAMILY,
       "scope":"Exploratory within-species association of leave-one-out photographic colour unusualness with thermal and moisture distance from centroid of all original sampled climate-complete photo locations, including unclassified photos. Margins standardized on each species' full reference. Jointly adjusted margins, six directional climate normals, broad XYZ geography, geographic centrality and calendar month. Species equal means; genus bootstrap family4. No outcome-variation gate; repeated5 descriptive. Photographic sampled climate centroid is not a true niche optimum or geographic range boundary. Colour unusualness is measured against the same classified records; no genetic morph rarity, selection or fitness inference, no observer split.",
       "status_counts":d.status.value_counts().to_dict(),"primary":summarize(d,SEED),
       "repeated5_descriptive":summarize(d[d.repeated5.eq(True)],SEED+1)}
    a.out.mkdir(parents=True,exist_ok=True)
    d.to_csv(a.out/"species_climate_margin_colour.csv.gz",index=False,compression={"method":"gzip","mtime":0},float_format="%.12g")
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_CLIMATE_MARGIN_COLOUR_COMPLETE",json.dumps(j,allow_nan=False),flush=True)
if __name__=="__main__":main()
