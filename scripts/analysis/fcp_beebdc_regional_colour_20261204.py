#!/usr/bin/env python3
"""Exploratory BeeBDC association; coverage gate and geographic holdout frozen before effects."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from scipy.spatial.distance import cdist
from fcp_geographic_bee_partner_turnover_20261204 import photos, distance_km, PHOTO_LABELS, FRACTIONS, sha

SEED=20261204
MIN_CELLS=6
MIN_TAXA=20
MIN_GENERA=10
MIN_RESIDUAL_DF=7
MIN_RESIDUAL_SD=.025
BOOT=4999
RARE=20
FOLDS=5
SALT="FCP_BEEBDC_20261204_BLOCK_V1"
PHOTO_SHA="8e7f10f0427927208485b2da6fa9c46bb681d6f3611e53b8dfdc606cfc8dabe6"
CLIMATE_SHA="00513224583665ec0f2f955a4ec252730c4deb2004cce9e793492a3f26df4dcf"
BEE_SHA="328a5116a6337d360af7f43cd482dca57220d83a0afdf6c8cc4609391d608b0b"
OUTCOMES=["categorical_corrected","continuous_corrected","categorical_raw","continuous_raw"]
TEMP=["BIO1","BIO5","BIO4"]
MOIST=["logBIO12","logBIO14","BIO15"]

def rare_expect(n,c):
    k=np.arange(RARE+1)
    n=np.asarray(n,dtype=int);c=np.asarray(c,dtype=int)
    assert np.all(n>=RARE) and np.all(c>=0) and np.all(c<=n)
    return (hypergeom.pmf(k[None,:],n[:,None],c[:,None],RARE)*np.sqrt(k[None,:]/RARE)).sum(axis=1)

def centroid(y,n,u,v):
    raw=.5*((y[u]-y[v])**2).sum(1)
    err=(1-(y*y).sum(1))/(n-1)
    assert np.all(err>=-1e-9)
    return raw-.5*(err[u]+err[v]),raw

def fold_for(i,j):
    return int.from_bytes(hashlib.sha256(f"{SALT}:{int(i)}:{int(j)}".encode()).digest()[:8],"big")%FOLDS

def get_scale(g):
    a=g[TEMP+MOIST].to_numpy(float)
    sd=a.std(axis=0)
    return a.mean(axis=0),np.where(sd>1e-12,sd,1.)

def pairdata(g,bee,scale):
    u,v=np.triu_indices(len(g),1)
    c=g[["c_"+k for k in PHOTO_LABELS]].to_numpy(float)
    h=g[["s_"+k for k in FRACTIONS]].to_numpy(float)
    n=g.photo_n.to_numpy(float)
    yc,rc=centroid(c,n,u,v);yh,rh=centroid(h,n,u,v)
    y=np.column_stack([yc,yh,rc,rh])
    ids=g.bee_index.to_numpy(int)
    x=bee[ids[u],ids[v]]
    dist=distance_km(g.latitude.to_numpy(float),g.longitude.to_numpy(float),u,v)
    m,sd=scale
    env=(g[TEMP+MOIST].to_numpy(float)-m)/sd
    td=np.sqrt(((env[u,:3]-env[v,:3])**2).mean(1))
    md=np.sqrt(((env[u,3:]-env[v,3:])**2).mean(1))
    e=np.log1p(g.bee_units.to_numpy(float));p=np.log1p(n)
    z=np.column_stack([np.ones(len(u)),np.log1p(dist),td,md,
        (e[u]+e[v])/2,np.abs(e[u]-e[v]),(p[u]+p[v])/2])
    assert np.isfinite(x).all() and np.isfinite(y).all() and np.isfinite(z).all()
    return z,x,y,u,v

def fit(z,x,y):
    q,s,vt=np.linalg.svd(z,full_matrices=False)
    rank=int((s>s[0]*max(z.shape)*np.finfo(float).eps*10).sum())
    if len(x)-rank-1<MIN_RESIDUAL_DF:return None
    q=q[:,:rank]
    rx=x-q@(q.T@x)
    res_sd=float(rx.std())
    if res_sd<MIN_RESIDUAL_SD:return None
    pinv=(vt[:rank].T/s[:rank])@q.T
    bx=pinv@x;by=pinv@y
    slope=rx@(y-z@by)/float(rx@rx)
    return {"slope":slope,"bx":bx,"by":by,"rank":rank,"residual_sd":res_sd}

def load_inputs(a):
    d=a.coverage
    receipt=json.loads((d/"results.json").read_text())
    assert receipt["status"]=="coverage_gate_pass_only"
    assert receipt["source"]["observed_sha256"]==BEE_SHA
    assert receipt["photo_sha256"]==sha(a.photos)==PHOTO_SHA
    assert receipt["climate_sha256"]==sha(a.climate)==CLIMATE_SHA
    support=receipt["matched_support"]
    assert support["taxa_ge6_matched_cells"]==840 and support["genera_ge6_matched_cells"]==487
    counts=pd.read_csv(d/"bee_genus_incidence_by_cell.csv.gz")
    cells=pd.read_csv(d/"bee_cell_coverage.csv")
    assert not counts.duplicated(["ix","iy","bee_genus"]).any()
    assert counts.incidence_units.gt(0).all()
    assert int(counts.incidence_units.sum())==421368==receipt["bee_occurrence_coverage"]["incidence_units"]
    chk=counts.groupby(["ix","iy"],sort=True).incidence_units.sum().rename("bee_units").reset_index()
    pd.testing.assert_frame_equal(chk,cells[["ix","iy","bee_units"]].sort_values(["ix","iy"]).reset_index(drop=True),check_dtype=False)
    eligible=cells.loc[cells.bee_units.ge(RARE)&cells.fine_cells.ge(3)].copy()
    assert len(eligible)==support["eligible_bee_cells"]==2050
    names,panel,pcov=photos(a.photos,a.climate)
    assert len(names)==4475 and pcov==receipt["photo_coverage"]
    panel=panel.loc[panel.photo_n.ge(3)].merge(eligible,on=["ix","iy"],how="inner",validate="many_to_one")
    old=pd.read_csv(d/"matched_plant_cell_coverage.csv")
    keys=["species","ix","iy"]
    cols=list(old.columns)
    pd.testing.assert_frame_equal(panel[cols].sort_values(keys).reset_index(drop=True),
                                  old.sort_values(keys).reset_index(drop=True),check_dtype=False)
    assert len(panel)==support["matched_plant_cells"]==12627
    assert panel.species.nunique()==3037
    eligible_species=panel.groupby("species").size()
    eligible_species=eligible_species[eligible_species.ge(MIN_CELLS)].index
    assert len(eligible_species)==840
    panel=panel.loc[panel.species.isin(eligible_species)].sort_values(keys).copy()
    # Include only the exact matched regional cells; all genus counts remain in denominator.
    region=panel[["ix","iy","bee_units"]].drop_duplicates().sort_values(["ix","iy"]).reset_index(drop=True)
    region["bee_index"]=np.arange(len(region))
    rr=counts.merge(region,on=["ix","iy"],how="inner",validate="many_to_one")
    rr["a"]=rare_expect(rr.bee_units.to_numpy(),rr.incidence_units.to_numpy())
    mat=rr.pivot(index="bee_index",columns="bee_genus",values="a").reindex(index=region.bee_index).fillna(0.).to_numpy(float)
    assert mat.shape[0]==len(region) and np.isfinite(mat).all()
    bee=.5*cdist(mat,mat,metric="sqeuclidean")
    assert np.min(bee)>=0 and np.max(bee)<=1+1e-10 and np.allclose(np.diag(bee),0)
    panel=panel.merge(region[["ix","iy","bee_index"]],on=["ix","iy"],validate="many_to_one")
    panel["block_x"]=panel.ix//5;panel["block_y"]=panel.iy//5
    panel["fold"]=[fold_for(i,j) for i,j in zip(panel.block_x,panel.block_y)]
    assert panel.groupby(["ix","iy"]).fold.nunique().max()==1
    assert panel.groupby(["block_x","block_y"]).fold.nunique().max()==1
    return names,panel,bee,{"coverage_receipt_sha256":sha(d/"results.json"),
        "genus_ledger_sha256":sha(d/"bee_genus_incidence_by_cell.csv.gz"),
        "matched_ledger_sha256":sha(d/"matched_plant_cell_coverage.csv"),
        "coverage_matched_support":support,"candidate_cells":len(panel),
        "candidate_distinct_regions":len(region),"candidate_blocks":int(panel[["block_x","block_y"]].drop_duplicates().shape[0]),
        "candidate_species":len(eligible_species)}

def full_fits(groups,bee):
    rows=[]
    for sp,g in groups:
        z,x,y,u,v=pairdata(g,bee,get_scale(g))
        f=fit(z,x,y)
        if f is None:continue
        row={"species":sp,"genus":sp.split()[0],"cells":len(g),"pairs":len(x),
             "rank":f["rank"],"predictor_residual_sd":f["residual_sd"]}
        row.update(dict(zip(OUTCOMES,map(float,f["slope"]))))
        rows.append(row)
    r=pd.DataFrame(rows,columns=["species","genus","cells","pairs","rank","predictor_residual_sd"]+OUTCOMES)
    enough=len(r)>=MIN_TAXA and r.genus.nunique()>=MIN_GENERA
    out={"status":"estimable_exploratory" if enough else "insufficient_multitaxon_support",
         "taxa":len(r),"genera":int(r.genus.nunique()),"cells":int(r.cells.sum()),
         "pairs_descriptive":int(r.pairs.sum()),"effects":{}}
    for k in OUTCOMES:
        x=r[k].to_numpy(float)
        e={"mean":float(x.mean()) if len(x) else None,"positive":int((x>0).sum()),"negative":int((x<0).sum()),
           "family2_interval":None}
        if enough and k.endswith("_corrected"):
            blocks=[b[k].to_numpy(float) for _,b in r.groupby("genus",sort=True)]
            rng=np.random.default_rng(SEED)
            draw=[np.concatenate([blocks[i] for i in rng.integers(len(blocks),size=len(blocks))]).mean() for _ in range(BOOT)]
            e["family2_interval"]=np.quantile(draw,[.0125,.9875]).tolist()
        out["effects"][k]=e
    return r,out

def spatial_cv(groups,bee):
    rows=[];used_blocks=set();folds=[]
    for fold in range(FOLDS):
        trained={};test=[]
        for sp,g in groups:
            tr=g.loc[g.fold.ne(fold)];te=g.loc[g.fold.eq(fold)]
            if len(tr)<MIN_CELLS:continue
            scale=get_scale(tr)
            z,x,y,u,v=pairdata(tr,bee,scale)
            f=fit(z,x,y[:,:2])
            if f is None:continue
            trained[sp]=(scale,f)
            if len(te)>=2:test.append((sp,te))
        slopes=np.stack([f["slope"] for _,f in trained.values()]) if trained else np.empty((0,2))
        common=slopes.mean(0) if len(slopes) else np.array([np.nan,np.nan])
        rf=[]
        for sp,g in test:
            scale,f=trained[sp]
            z,x,y,u,v=pairdata(g,bee,scale)
            baseline=z@f["by"]
            augmented=baseline+(x-z@f["bx"])[:,None]*common[None,:]
            truth=y[:,:2]
            eb=((truth-baseline)**2).mean(0);ea=((truth-augmented)**2).mean(0)
            row={"species":sp,"genus":sp.split()[0],"fold":fold,"test_cells":len(g),"test_pairs":len(x),
                 "categorical_baseline":float(eb[0]),"categorical_augmented":float(ea[0]),
                 "continuous_baseline":float(eb[1]),"continuous_augmented":float(ea[1])}
            rf.append(row);rows.append(row)
            used_blocks.update(zip(g.block_x,g.block_y))
        fr=pd.DataFrame(rf)
        rec={"fold":fold,"train_taxa":len(trained),"test_taxa":len(fr),
             "common_slope":common.tolist() if len(trained) else None}
        for k in ("categorical","continuous"):
            rec[k+"_mse_gain"]=float((fr[k+"_baseline"]-fr[k+"_augmented"]).mean()) if len(fr) else None
        folds.append(rec)
    columns=["species","genus","fold","test_cells","test_pairs","categorical_baseline","categorical_augmented","continuous_baseline","continuous_augmented"]
    r=pd.DataFrame(rows,columns=columns)
    # Average within each species over its held-out pairs, then weight species equally.
    if len(r):
        for k in ("categorical","continuous"):
            for a in ("baseline","augmented"):
                r[k+"_"+a+"_sum"]=r[k+"_"+a]*r.test_pairs
        sums=r.groupby("species")[["test_pairs"]+[k+"_"+a+"_sum" for k in ("categorical","continuous") for a in ("baseline","augmented")]].sum()
    else:sums=pd.DataFrame()
    ntaxa=int(r.species.nunique());ngenera=int(r.genus.nunique());nf=sum(x["test_taxa"]>=5 for x in folds)
    enough=ntaxa>=MIN_TAXA and ngenera>=MIN_GENERA and len(used_blocks)>=10 and nf>=4
    out={"status":"transport_support_pass" if enough else "insufficient_transport_support","taxa":ntaxa,"genera":ngenera,
        "heldout_blocks":len(used_blocks),"folds_ge5_taxa":nf,"pairs_descriptive":int(r.test_pairs.sum()),
        "folds":folds,"effects":{}}
    for k in ("categorical","continuous"):
        if len(sums):
            b=float((sums[k+"_baseline_sum"]/sums.test_pairs).mean())
            a=float((sums[k+"_augmented_sum"]/sums.test_pairs).mean())
        else:b=a=None
        out["effects"][k]={"species_equal_baseline_mse":b,"species_equal_augmented_mse":a,
                          "mse_gain":b-a if b is not None else None,
                          "folds_positive":sum(f[k+"_mse_gain"] is not None and f[k+"_mse_gain"]>0 for f in folds)}
    return r,out

def selftest():
    assert np.allclose(rare_expect(np.array([20,20,20]),np.array([0,5,20])),[0,.5,1])
    y=np.array([[1.,0.],[0.,1.],[.5,.5]])
    corr,raw=centroid(y,np.array([3.,3.,3.]),np.array([0,0]),np.array([1,2]))
    assert np.allclose(raw,[1,.25]) and np.allclose(corr,[1,.125])
    rng=np.random.default_rng(1);z=np.column_stack([np.ones(50),rng.normal(size=(50,6))])
    x=rng.normal(size=50);y=z@rng.normal(size=(7,2))+x[:,None]*[.3,-.2]
    f=fit(z,x,y)
    assert f is not None and np.allclose(f["slope"],[.3,-.2])
    assert fold_for(0,0)==fold_for(0,0)
    print("FCP_BEEBDC_REGIONAL_COLOUR_SELFTEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser();p.add_argument("--self-test",action="store_true")
    for k in ("photos","climate","coverage","out"):p.add_argument("--"+k,type=Path)
    a=p.parse_args()
    selftest()
    if a.self_test:return
    assert all(getattr(a,k) is not None for k in ("photos","climate","coverage","out"))
    a.out.mkdir(parents=True,exist_ok=True)
    names,panel,bee,src=load_inputs(a)
    groups=[(sp,g.reset_index(drop=True)) for sp,g in panel.groupby("species",sort=True)]
    r,full=full_fits(groups,bee);cv,transport=spatial_cv(groups,bee)
    cover=names.copy()
    cover["candidate_cells"]=cover.species.map(panel.groupby("species").size()).fillna(0).astype(int)
    cover["full_fit"]=cover.species.isin(r.species)
    cover["heldout_evaluation"]=cover.species.isin(cv.species)
    assert len(cover)==4475 and cover.inat_taxon_id.is_unique
    r.to_csv(a.out/"species_contrasts.csv",index=False)
    cv.to_csv(a.out/"heldout_species_fold_scores.csv",index=False)
    cover.to_csv(a.out/"species_coverage_4475.csv",index=False)
    panel[["species","ix","iy","block_x","block_y","fold","photo_n","bee_units"]].to_csv(a.out/"matched_candidate_cells_and_folds.csv",index=False)
    j={"stage":"Exploratory regional specimen bee composition and corrected photo-colour centroid turnover",
       "photo_sha256":PHOTO_SHA,"climate_sha256":CLIMATE_SHA,"bee_source_sha256":BEE_SHA,
       "input_coverage":src,"full_sample":full,"spatial_transport":transport,
       "scope":"Exact coverage artifact; rarefied expected sqrt genus frequencies from hypergeometric distribution (20 units), finite-photo centroid correction; 100 km cells, fixed species-level residual fit and genus bootstrap for two corrected endpoints only. Deterministic global 500 km blocks, five folds, no shared train/test cells in each fold, train-only nuisance and common bee slope. Pair dependence and shared geographic coverage prevent causal interpretation or independent replication. Heldout performance is descriptive. No visits, contemporary availability, genetic morphs, pigment or fitness inference. Raw centroid slopes are descriptive sensitivities."}
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_BEEBDC_REGIONAL_COLOUR_COMPLETE",json.dumps(j,allow_nan=False),flush=True)

if __name__=="__main__":main()
