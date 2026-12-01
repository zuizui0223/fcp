#!/usr/bin/env python3
"""Test whether externally pooled climate slopes improve colour prediction.

Leave the entire focal genus out of the climate-coefficient prior. Use
only focal-species training photographs for the baseline and covariate
centering. Evaluate the exact frozen geographic holdouts, climate analog
masks, and eligible species from the earlier prediction experiment.
No observer split or test-outcome tuning.
"""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from fcp4475_spatial_climate_transfer_20261201 import (
    prepare_climate,BIO,SOURCE_SHA,BIO_ARCHIVE_SHA,TOTAL_ROWS,TOTAL_TAXA,
    CLASSIFIABLE_ROWS,PHOTO_LABELS,load_original,design,fold_geometry,
    simplex,predict,MIN_PHOTOS,MIN_TEST,ANALOG_RMS,MIN_FOLDS,MIN_ANALOG_TEST,
    BLOCK_DEG,BUFFER_KM,RIDGE,
)
PRIOR_ARTIFACT=15462610960
PRIOR_SHA="de0e7d5cdbb10ce993d470564f9d95d1ac1381547cb3daa4e19fbc41f53a38e1"
SEED=20261201
BOOT=3999
FAMILY=4
OUTCOMES=("categorical","continuous")
NAMES=[f"{y}_gain_vs_{m}" for y in OUTCOMES for m in ("geography","season")]

def read_prior(path):
    b=path.read_bytes()
    assert hashlib.sha256(b).hexdigest()==PRIOR_SHA
    with zipfile.ZipFile(io.BytesIO(b)) as z:
        names=[n for n in z.namelist() if n.rsplit("/",1)[-1]=="species_spatial_climate_transfer.csv.gz"]
        assert len(names)==1
        d=pd.read_csv(io.BytesIO(z.read(names[0])),compression="gzip")
    assert len(d)==4475 and d.inat_taxon_id.is_unique
    assert d.status.eq("estimable").sum()==1853
    assert d.loc[d.status.eq("estimable"),"analog_test_photos"].sum()==59023
    return d.set_index("inat_taxon_id")

def matched(e,c):
    cols=["photo_id","latitude","longitude",*["z"+k for k in BIO]]
    g=c[["photo_id","date","morph","palette_norm9"]].merge(e[cols],on="photo_id",validate="one_to_one")
    g=g.loc[g.date.notna()].reset_index(drop=True)
    return g

def data(g):
    D,C=design(g)
    labels=pd.Categorical(g.morph,categories=PHOTO_LABELS).codes
    assert (labels>=0).all()
    P=np.stack(g.palette_norm9.to_numpy()).astype(float)
    assert np.allclose(P.sum(axis=1),1)
    return D,C,np.column_stack([np.eye(4)[labels],P])

def stats(g):
    # Common slopes are learned from residual climate variation after
    # species-specific season/geography nuisance projection. Weight each
    # species' full sufficient statistic by 1/n, not by its fitted slope.
    D,C,Y=data(g)
    Z=np.column_stack([np.ones(len(g)),D["geography"]])
    A=np.column_stack([C,Y])
    R=A-Z@np.linalg.lstsq(Z,A,rcond=1e-9)[0]
    X=R[:,:4];Q=R[:,4:]
    if np.linalg.norm(X)<1e-8:return None
    return X.T@X/len(g),X.T@Q/len(g)

def coefficients(gram,rhs,n):
    assert n>0
    # Fixed .10 ridge in global climate-domain units; learned from all
    # other genera only. No outcome selection or response tuning.
    return np.linalg.solve(gram+n*RIDGE*np.eye(4),rhs)

def prediction_with_prior(X,C,Y,tr,te,beta):
    # Fit exactly the earlier train-only geography/season ridge baseline
    # to colour after subtracting the externally trained climate term.
    # Add the term back at test locations and project onto simplex once.
    # Climate centering at focal train mean removes arbitrary level shift.
    A=C-C[tr].mean(axis=0)
    Q=Y-A@beta
    mu=X[tr].mean(axis=0);sd=X[tr].std(axis=0)
    keep=sd>1e-8
    center=Q[tr].mean(axis=0)
    if keep.any():
        Z=(X[:,keep]-mu[keep])/sd[keep]
        z=Z[tr]
        coef=np.linalg.solve(z.T@z+len(tr)*RIDGE*np.eye(z.shape[1]),z.T@(Q[tr]-center))
        base=center+Z[te]@coef
    else:
        base=np.tile(center,(len(te),1))
    return simplex(base+A[te]@beta)

def one(g,beta,old):
    D,C,Y=data(g)
    rec={"analog_test_photos":0,"eligible_folds":0,"analog_folds":0,"test_photos":0}
    rows=[]
    for tr,te,km in fold_geometry(g.latitude.to_numpy(float),g.longitude.to_numpy(float)):
        rec["eligible_folds"]+=1
        mindist=np.sqrt(np.mean((C[te,None,:]-C[None,tr,:])**2,axis=2)).min(axis=1)
        analog=mindist<=ANALOG_RMS
        rec["analog_folds"]+=int(analog.sum()>=MIN_TEST)
        rec["test_photos"]+=len(te)
        rec["analog_test_photos"]+=int(analog.sum())
        if not analog.any():continue
        row={}
        for name,slice_ in (("categorical",slice(0,4)),("continuous",slice(4,13))):
            y=Y[:,slice_]
            for model in ("geography","season"):
                p=predict(D[model],y,tr,te)
                row[f"{name}_{model}"]=.5*np.sum((p-y[te])**2,axis=1)[analog]
            p=prediction_with_prior(D["geography"],C,y,tr,te,beta[:,slice_])
            row[f"{name}_pooled"]=.5*np.sum((p-y[te])**2,axis=1)[analog]
            # Same original model evaluated on same fold to verify exact
            # photo and loss reconstruction.
            p=predict(D["climate_geography"],y,tr,te)
            row[f"{name}_original"]=.5*np.sum((p-y[te])**2,axis=1)[analog]
        rows.append(row)
    for k,v in rec.items():assert v==int(old[k]),(k,v,old[k])
    assert rows
    for k in rows[0]:
        rec[k]=float(np.concatenate([z[k] for z in rows]).mean())
    for y in OUTCOMES:
        for m,oldm in (("geography","geography"),("season","season"),("original","climate_geography")):
            assert abs(rec[f"{y}_{m}"]-old[f"analog_{y}_loss_{oldm}"])<1e-9
        for m in ("geography","season"):
            rec[f"{y}_gain_vs_{m}"]=rec[f"{y}_{m}"]-rec[f"{y}_pooled"]
    return rec

def summarize(d):
    n=len(d);G=d.genus.nunique()
    assert n==1853 and G==848 and d.analog_test_photos.sum()==59023
    A=d[NAMES].to_numpy(float)
    codes,_=pd.factorize(d.genus,sort=True)
    S=np.zeros((G,FAMILY));np.add.at(S,codes,A)
    ct=np.bincount(codes,minlength=G)
    rng=np.random.default_rng(SEED);draws=[]
    for _ in range(BOOT):
        w=np.bincount(rng.integers(G,size=G),minlength=G)
        draws.append(w@S/(w@ct))
    bs=np.asarray(draws)
    ci=np.quantile(bs,[.025,.975],axis=0)
    fam=np.quantile(bs,[.025/FAMILY,1-.025/FAMILY],axis=0)
    return {"n":n,"genera":int(G),"analog_test_photos":int(d.analog_test_photos.sum()),
       "mean_losses":{f"{y}_{m}":float(d[f"{y}_{m}"].mean()) for y in OUTCOMES for m in ("season","geography","original","pooled")},
       "effects":{k:{"species_equal_mean_loss_reduction":float(A[:,i].mean()),
                     "positive_fraction":float((A[:,i]>0).mean()),
                     "genus_ci95":ci[:,i].tolist(),"bonferroni4_approx95":fam[:,i].tolist()}
                  for i,k in enumerate(NAMES)}}

def selftest():
    rng=np.random.default_rng(45)
    X=rng.normal(size=(100,3));C=rng.normal(size=(100,4))
    Y=rng.dirichlet(np.ones(4),size=100)
    tr=np.arange(60);te=np.arange(60,100)
    p=prediction_with_prior(X,C,Y,tr,te,np.zeros((4,4)))
    assert np.allclose(p,predict(X,Y,tr,te),atol=1e-12)
    gram=np.eye(4);rhs=np.ones((4,13))
    assert np.allclose(coefficients(gram,rhs,1),rhs/1.1)
    print("FCP_POOLED_CLIMATE_TRANSFER_SELFTEST_PASS")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("photos","worldclim-bio","prior-transfer","out"):p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();selftest()
    if a.self_test:return
    assert a.photos and a.worldclim_bio and a.prior_transfer and a.out
    old=read_prior(a.prior_transfer)
    raw,cl=load_original(a.photos);env,scales=prepare_climate(raw,a.worldclim_bio)
    assert len(env)==447446
    eg={int(t):g for t,g in env.groupby("inat_taxon_id",sort=False)}
    cg={int(t):g for t,g in cl.groupby("inat_taxon_id",sort=False)}
    gs={};rs={};ns={};samples={};ledger=[]
    for tid,g0 in raw.groupby("inat_taxon_id",sort=True):
        tid=int(tid);species=str(g0.species.iloc[0]);genus=species.split()[0]
        g=matched(eg.get(tid,env.iloc[:0]),cg.get(tid,cl.iloc[:0]))
        assert len(g)==int(old.loc[tid,"matched_photos"])
        rec=dict(inat_taxon_id=tid,species=species,genus=genus,matched_photos=len(g),
                 classifiable_photos=len(cg.get(tid,cl.iloc[:0])),prior_status=str(old.loc[tid,"status"]))
        z=stats(g) if len(g)>=MIN_PHOTOS else None
        rec["contributes_prior"]=z is not None
        if z is not None:
            G,R=z
            if genus not in gs:gs[genus]=np.zeros((4,4));rs[genus]=np.zeros((4,13));ns[genus]=0
            gs[genus]+=G;rs[genus]+=R;ns[genus]+=1
        if rec["prior_status"]=="estimable":samples[tid]=(genus,g)
        ledger.append(rec)
    d=pd.DataFrame(ledger)
    assert len(d)==4475 and d.classifiable_photos.sum()==227107 and len(samples)==1853
    gram=sum(gs.values());rhs=sum(rs.values());n=sum(ns.values())
    results=[]
    for tid,(genus,g) in samples.items():
        # Subtract EVERY species in the focal genus, not just focal taxon.
        N=n-ns.get(genus,0)
        beta=coefficients(gram-gs.get(genus,0),rhs-rs.get(genus,0),N)
        rec=one(g,beta,old.loc[tid])
        results.append(dict(inat_taxon_id=tid,genus=genus,prior_training_species=N,**rec))
    out=pd.DataFrame(results)
    d=d.merge(out.drop(columns="genus"),on="inat_taxon_id",how="left",validate="one_to_one")
    j={"source_taxa":TOTAL_TAXA,"source_photos":TOTAL_ROWS,"source_classified":CLASSIFIABLE_ROWS,
       "photo_sha256":SOURCE_SHA,"bio_sha256":BIO_ARCHIVE_SHA,"prior_transfer_artifact":PRIOR_ARTIFACT,
       "prior_transfer_sha256":PRIOR_SHA,"climate_scaling":scales,"prior_training_species_total":n,
       "prior_training_genera":len(gs),"min_prior_training_species":int(out.prior_training_species.min()),
       "primary_family":FAMILY,"bootstrap":BOOT,
       "scope":"Post hoc leave-entire-genus-out pooled climate slopes plus within-species training-only geography/season baseline. Four primary paired loss reductions on EXACT earlier 1853 species and 59023 climate-analog test photos. Prior uses other genera across sampled regions, including regions held out for focal species; this is not geographic holdout of the entire flora. Prior coefficients in fixed global climate units, equal species sufficient-statistic weight with residual exposure-dependent information. No test focal-genus outcomes in prior, no observer split or tuning on test. Negative or positive results concern this specific transfer estimator, not absence/presence of all environmental information or causal genetic adaptation.",
       "primary":summarize(out)}
    a.out.mkdir(parents=True,exist_ok=True)
    d.to_csv(a.out/"species_pooled_climate_transfer.csv.gz",index=False,compression={"method":"gzip","mtime":0},float_format="%.12g")
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_POOLED_CLIMATE_TRANSFER_COMPLETE",json.dumps(j,allow_nan=False),flush=True)

if __name__=="__main__":main()
