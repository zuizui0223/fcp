#!/usr/bin/env python3
"""Out-of-region prediction of within-species photographic colour.

Fixed 5-degree geographic holdouts and 250-km buffer, identical train/test
sets across models. Primary test on held-out photos with climate analogues
in the remaining training region. No observer splitting or tuning on test
colour. This estimates predictive transfer, not causal local adaptation.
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
BLOCK_DEG=5.
BUFFER_KM=250.
ANALOG_RMS=.5
MIN_PHOTOS=40
MIN_TRAIN=25
MIN_TEST=5
MIN_FOLDS=2
MIN_ANALOG_TEST=10
RIDGE=.10
MODELS=("season","geography","climate_geography")
OUTCOMES=("categorical","continuous")
NAMES=[f"{y}_gain_vs_{m}" for y in OUTCOMES for m in ("geography","season")]

def simplex(a):
    # Euclidean projection onto probability simplex, independently per row.
    a=np.asarray(a,float)
    u=np.sort(a,axis=1)[:,::-1]
    j=np.arange(1,a.shape[1]+1)[None,:]
    cs=np.cumsum(u,axis=1)-1
    k=(u-cs/j>0).sum(axis=1)
    theta=cs[np.arange(len(a)),k-1]/k
    q=np.maximum(a-theta[:,None],0)
    assert np.allclose(q.sum(axis=1),1)
    return q

def predict(X,Y,tr,te):
    # All feature centering, scaling, and intercepts are learned on train.
    mu=X[tr].mean(axis=0);sd=X[tr].std(axis=0)
    keep=sd>1e-8
    center=Y[tr].mean(axis=0)
    if not keep.any():return np.tile(center,(len(te),1))
    A=(X[:,keep]-mu[keep])/sd[keep]
    xt=A[tr];yt=Y[tr]-center
    beta=np.linalg.solve(xt.T@xt+len(tr)*RIDGE*np.eye(xt.shape[1]),xt.T@yt)
    return simplex(center+A[te]@beta)

def design(g):
    month=g.date.dt.month.to_numpy(float)
    phase=2*np.pi*(month-1)/12
    season=np.column_stack([np.sin(phase),np.cos(phase)])
    lat=np.deg2rad(g.latitude.to_numpy(float));lon=np.deg2rad(g.longitude.to_numpy(float))
    geo=np.column_stack([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])
    z=g[["z"+k for k in BIO]].to_numpy(float)
    # Fixed, outcome-blind climatic domains from prior global photo support.
    clim=np.column_stack([z[:,:2].mean(axis=1),z[:,2:4].mean(axis=1),z[:,4],z[:,5]])
    return {"season":season,"geography":np.column_stack([season,geo]),
            "climate_geography":np.column_stack([season,geo,clim])},clim

def fold_geometry(lat,lon):
    # 5-degree lat/lon blocks define held-out regions; actual great-circle
    # buffer makes training exclusion independent of latitude distortion.
    lat=np.asarray(lat,float);lon=np.asarray(lon,float);n=len(lat)
    ix=np.minimum(35,np.floor((90-lat)/BLOCK_DEG).astype(int))*72+np.floor((lon%360)/BLOCK_DEG).astype(int)
    u,v=np.triu_indices(n,1)
    km=np.zeros((n,n))
    km[u,v]=distance_km(lat,lon,u,v);km[v,u]=km[u,v]
    for b in np.unique(ix):
        te=np.flatnonzero(ix==b)
        if len(te)<MIN_TEST:continue
        tr=np.flatnonzero((ix!=b)&(km[:,te].min(axis=1)>=BUFFER_KM))
        if len(tr)<MIN_TRAIN:continue
        assert km[np.ix_(tr,te)].min()>=BUFFER_KM-1e-9
        yield tr,te,km

def one(e,c):
    r={"reference_photos":len(e),"classifiable_photos":len(c),"matched_photos":0,
       "eligible_folds":0,"analog_folds":0,"test_photos":0,"analog_test_photos":0,
       "status":"insufficient_matched_photos"}
    cols=["photo_id","latitude","longitude",*["z"+k for k in BIO]]
    g=c[["photo_id","date","morph","palette_norm9"]].merge(e[cols],on="photo_id",validate="one_to_one")
    g=g.loc[g.date.notna()].reset_index(drop=True)
    n=len(g);r["matched_photos"]=n
    if n<MIN_PHOTOS:return r
    D,C=design(g)
    labels=pd.Categorical(g.morph,categories=PHOTO_LABELS).codes
    assert (labels>=0).all()
    P=np.stack(g.palette_norm9.to_numpy()).astype(float)
    assert np.allclose(P.sum(axis=1),1)
    Y=(np.eye(4)[labels],P)
    results=[]
    folds=0;analogs=0
    for tr,te,km in fold_geometry(g.latitude.to_numpy(float),g.longitude.to_numpy(float)):
        folds+=1
        mindist=np.sqrt(np.mean((C[te,None,:]-C[None,tr,:])**2,axis=2)).min(axis=1)
        yes=mindist<=ANALOG_RMS
        analogs+=int(yes.sum()>=MIN_TEST)
        item={"analog":yes,"distance":mindist,"test_index":te}
        for outcome,y in zip(OUTCOMES,Y):
            for m in MODELS:
                pred=predict(D[m],y,tr,te)
                # Half squared Euclidean distance, bounded in [0,1] for
                # both one-hot categories and continuous palette vectors.
                item[f"{outcome}_{m}"]=.5*np.sum((pred-y[te])**2,axis=1)
        results.append(item)
    r.update(eligible_folds=folds,analog_folds=analogs)
    if not results:return dict(r,status="insufficient_spatial_holdouts")
    keys=results[0].keys()
    a={k:np.concatenate([v[k] for v in results]) for k in keys}
    assert len(np.unique(a["test_index"]))==len(a["test_index"])
    r.update(test_photos=len(a["analog"]),analog_test_photos=int(a["analog"].sum()),
             mean_test_analog_distance=float(a["distance"].mean()))
    # All supported test photos are retained descriptively. The primary
    # panel requires >=2 held-out regions with >=5 analog photos each.
    for tag,mask in (("all",np.ones(len(a["analog"]),bool)),("analog",a["analog"])):
        if not mask.any():continue
        for y in OUTCOMES:
            for m in MODELS:
                r[f"{tag}_{y}_loss_{m}"]=float(a[f"{y}_{m}"][mask].mean())
            for m in ("geography","season"):
                r[f"{tag}_{y}_gain_vs_{m}"]=r[f"{tag}_{y}_loss_{m}"]-r[f"{tag}_{y}_loss_climate_geography"]
    if folds<MIN_FOLDS or analogs<MIN_FOLDS or r["analog_test_photos"]<MIN_ANALOG_TEST:
        return dict(r,status="insufficient_climate_analog_holdouts")
    return dict(r,status="estimable")

def summarize(d,tag,seed):
    q=d.loc[d.status.eq("estimable")]
    n=len(q);G=q.genus.nunique()
    if n<50 or G<30:return {"status":"insufficient_species","n":n,"genera":int(G)}
    cols=[tag+"_"+k for k in NAMES]
    a=q[cols].to_numpy(float)
    assert np.isfinite(a).all()
    codes,_=pd.factorize(q.genus,sort=True)
    sums=np.zeros((G,FAMILY));np.add.at(sums,codes,a)
    counts=np.bincount(codes,minlength=G)
    rng=np.random.default_rng(seed);draws=[]
    for _ in range(BOOT):
        w=np.bincount(rng.integers(G,size=G),minlength=G)
        draws.append(w@sums/(w@counts))
    bs=np.asarray(draws)
    ci=np.quantile(bs,[.025,.975],axis=0)
    fam=np.quantile(bs,[.025/FAMILY,1-.025/FAMILY],axis=0)
    return {"status":"estimable","n":n,"genera":int(G),
            "test_photos":int(q[("analog_" if tag=="analog" else "")+"test_photos"].sum()),
            "median_eligible_folds":float(q.eligible_folds.median()),
            "median_analog_folds":float(q.analog_folds.median()),
            "mean_losses":{f"{y}_{m}":float(q[f"{tag}_{y}_loss_{m}"].mean())
                           for y in OUTCOMES for m in MODELS},
            "effects":{k:{"species_equal_mean_loss_reduction":float(a[:,i].mean()),
                          "median":float(np.median(a[:,i])),
                          "positive_fraction":float((a[:,i]>0).mean()),
                          "genus_ci95":ci[:,i].tolist(),
                          "bonferroni4_approx95":fam[:,i].tolist()}
                       for i,k in enumerate(NAMES)}}

def selftest():
    a=np.array([[-1.,2.,0.],[.2,.3,.5]])
    assert np.allclose(simplex(a),[[0,1,0],[.2,.3,.5]])
    rng=np.random.default_rng(45)
    X=rng.normal(size=(100,3))
    Y=np.tile([.2,.3,.5],(100,1))
    assert np.allclose(predict(X,Y,np.arange(60),np.arange(60,100)),Y[60:])
    # Holdout geometry has two remote regions; no adjacent-block leakage.
    lat=np.zeros(60);lon=np.repeat([1.,11.],30)+rng.uniform(0,.1,60)
    f=list(fold_geometry(lat,lon))
    assert len(f)==2 and all(len(tr)==len(te)==30 for tr,te,km in f)
    print("FCP_SPATIAL_CLIMATE_TRANSFER_SELFTEST_PASS")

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
    assert len(d)==TOTAL_TAXA and d.reference_photos.sum()==447446
    assert d.classifiable_photos.sum()==CLASSIFIABLE_ROWS
    j={"source_photos":TOTAL_ROWS,"source_taxa":TOTAL_TAXA,"source_classified":CLASSIFIABLE_ROWS,
       "photo_sha256":SOURCE_SHA,"bio_sha256":BIO_ARCHIVE_SHA,"climate_scaling":scales,
       "block_degrees":BLOCK_DEG,"buffer_km":BUFFER_KM,"climate_analog_rms":ANALOG_RMS,
       "ridge_penalty_mean_loss_scale":RIDGE,"bootstrap":BOOT,"primary_family":FAMILY,
       "scope":"Post hoc out-of-region predictive estimand. Fixed geographic folds and 250-km exclusion buffer. Train-only outcome and covariate scaling; fixed ridge penalty and probability-simplex projection, no test-colour tuning. Four primary loss reductions on climate-analog held-out photos: two outcomes, combined climate/geography/season vs geography/season and vs season alone. Same taxa and folds across models; all held-out test photos descriptive. Species-equal mean loss reductions, genus bootstrap. Eligibility depends on sampling and climate support, not observed colour variation. A positive gain implies transfer within sampled analog environments, not causal local adaptation, generalization to novel climate, inherited polymorphism or independent-platform validation. No observer split.",
       "status_counts":d.status.value_counts().to_dict(),
       "primary_analog":summarize(d,"analog",SEED),
       "all_test_same_species_descriptive":summarize(d,"all",SEED+1)}
    a.out.mkdir(parents=True,exist_ok=True)
    d.to_csv(a.out/"species_spatial_climate_transfer.csv.gz",index=False,compression={"method":"gzip","mtime":0},float_format="%.12g")
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_SPATIAL_CLIMATE_TRANSFER_COMPLETE",json.dumps(j,allow_nan=False),flush=True)

if __name__=="__main__":main()
