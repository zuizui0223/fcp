#!/usr/bin/env python3
"""Climate-associated part of matched far-minus-near recurring colour differences."""
import argparse,json,zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from fcp_distance_recurrence_20261211 import parent_pairs,distance_km,KEYS,KINDS,DISTANCE
from fcp_geographic_colour_persistence_20261206 import (
    load_original,all_coords_ok,xy,PHOTO_LABELS,CAT,PAL,COLS,year_split,sha,PHOTO_SHA
)
from fcp_full4475_hypothesis_census_20261021 import sample_climate,BIO_ARCHIVE_SHA

PARENT="82c34776d26f64b2dc36b107cb2de1b637fe89cd1c3397d976d8df1412560590"
CLIM=["BIO1","BIO5","BIO12","BIO14"]
PRED=["far","thermal_distance_5C","moisture_distance_log"]
MIN_TAXA=100
MIN_GENERA=40
BOOT=4999
SEED=20261211

def support(t):
    t=t.copy()
    t["distance_km"]=distance_km(t)
    t["far"]=(t.distance_km>DISTANCE).astype(int)
    counts=t.groupby(["species","month","far"]).size().unstack(fill_value=0).reindex(columns=[0,1],fill_value=0)
    common=counts[(counts[0]>0)&(counts[1]>0)]
    n=common.groupby("species").sum()
    kept=n[(n[0]>=3)&(n[1]>=3)]
    q=t.set_index(["species","month"]).loc[common.index].reset_index()
    return q[q.species.isin(kept.index)].copy()

def climate_cells(g):
    cut=year_split(g);assert cut is not None
    g=g.copy();g["era"]=(g.year>cut).astype(int)
    if not np.isfinite(g[CLIM].to_numpy(float)).all():return None
    g["thermal"]=(g.BIO1+g.BIO5)/2
    g["moisture"]=(np.log1p(g.BIO12)+np.log1p(g.BIO14))/2
    k=["thermal","moisture"]
    year=g.groupby(["ix","iy","month","era","year"],sort=True)[k].mean().reset_index()
    a=year.groupby(["ix","iy","month","era"],sort=True)[k].mean().reset_index()
    j=a[a.era.eq(0)].drop(columns="era").merge(a[a.era.eq(1)].drop(columns="era"),on=["ix","iy","month"],suffixes=("_early","_late"),validate="one_to_one")
    for v in k:j[v]=(j[v+"_early"]+j[v+"_late"])/2
    return j[["ix","iy","month"]+k]

def statistic(S,T,D,Y):
    # Pooled within-species/month weighted regression. S and T are centered
    # cross-products; D and Y are sums of species-level far-near contrasts.
    scale=np.sqrt(np.diag(S))
    if np.any(scale<=1e-12):return None
    R=S/np.outer(scale,scale)
    ev=np.linalg.eigvalsh(R)
    if ev[0]<=1e-8:return None
    residual=float(1-R[0,1:]@np.linalg.solve(R[1:,1:],R[1:,0]))
    beta=np.linalg.solve(R,T/scale[:,None])/scale[:,None]
    comp=D[1:]@beta[1:]
    assert np.allclose(D[0],1.,atol=1e-10)
    assert np.allclose(Y,beta[0]+comp,atol=1e-10)
    return np.stack([comp,beta[0]]),residual,float(ev[-1]/ev[0]),beta

def sufficient(g):
    s=np.zeros((3,3));t=np.zeros((3,2));d=np.zeros(3);y=np.zeros(2);overlap=0
    nm=g.month.nunique()
    for _,h in g.groupby("month",sort=True):
        x=h[PRED].to_numpy(float);z=h[list(KINDS)].to_numpy(float)
        f=h.far.to_numpy(int);assert set(f)=={0,1}
        w=np.where(f==0,.5/(f==0).sum(),.5/(f==1).sum())/nm
        xc=x-(w@x)*nm;zc=z-(w@z)*nm
        s+=xc.T@(w[:,None]*xc);t+=xc.T@(w[:,None]*zc)
        d+=(x[f==1].mean(0)-x[f==0].mean(0))/nm
        y+=(z[f==1].mean(0)-z[f==0].mean(0))/nm
        # Range overlap is descriptive, not exact multidimensional matching.
        overlap+=int(all(max(x[f==0,k].min(),x[f==1,k].min())<=min(x[f==0,k].max(),x[f==1,k].max()) for k in [1,2]))
    assert abs(s[0,0]-.25)<1e-10 and abs(d[0]-1)<1e-10
    return s,t,d,y,overlap

def selftest():
    rng=np.random.default_rng(7)
    x=rng.normal(size=(50,3));x[:,0]=np.repeat([0,1],25)
    b=np.array([[.01,.02],[.03,-.01],[.04,.05]])
    g=pd.DataFrame(x,columns=PRED);g["month"]=1;g[list(KINDS)]=x@b+1
    s,t,d,y,_=sufficient(g)
    f=statistic(s,t,d,y)
    assert f is not None and np.allclose(f[3],b)
    assert np.allclose(f[0][1],b[0])
    print("FCP_DISTANCE_CLIMATE_SELFTEST_PASS",flush=True)

def main():
    p=argparse.ArgumentParser()
    for k in ("photos","climate","parent","out"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args();selftest()
    assert sha(a.photos)==PHOTO_SHA and sha(a.climate)==BIO_ARCHIVE_SHA and sha(a.parent)==PARENT
    with zipfile.ZipFile(a.parent) as z:
        assert z.testzip() is None
        old=pd.read_csv(z.open("parent_pair_opportunity.csv"))
        ledger=pd.read_csv(z.open("distance_recurrence_species.csv")).set_index("species")
    assert len(old)==10647 and old.species.nunique()==1332 and not old.duplicated(KEYS).any()
    q=support(old)
    assert len(q)==4985 and q.species.nunique()==377 and q[["species","month"]].drop_duplicates().shape[0]==518
    assert set(q.species)==set(ledger.index)
    raw,d=load_original(a.photos);assert len(raw)==447500 and len(d)==227107
    z=d.loc[all_coords_ok(d)&d.latitude.abs().lt(86)&d.longitude.lt(180)&d.date.notna()&d.observation_id.notna()].copy()
    z["year"]=z.date.dt.year.astype(int);z["month"]=z.date.dt.month.astype(int)
    xx,yy=xy(z.latitude,z.longitude);z["ix"]=np.floor(xx/100000).astype(int);z["iy"]=np.floor(yy/100000).astype(int)
    for k,label in zip(CAT,PHOTO_LABELS):z[k]=z.morph.eq(label).astype(float)
    for i,k in enumerate(PAL):z[k]=np.sqrt(np.array([x[i] for x in z.palette_norm9]))
    key=["inat_taxon_id","species","year","month","ix","iy"]
    distinct=z[["observation_id"]+key].drop_duplicates()
    conflict=distinct.groupby("observation_id").size()
    z=z[~z.observation_id.isin(conflict[conflict.gt(1)].index)]
    assert len(z)==227107
    z=z[z.species.isin(ledger.index)].copy()
    z=sample_climate(z,a.climate)
    obs=z.groupby(["observation_id"]+key,sort=True)[COLS+CLIM].mean().reset_index()
    assert obs.observation_id.is_unique
    blocks=[];stats=[];missing=[];err=0.;checked=0
    for sp,g in obs.groupby("species",sort=True):
        r=parent_pairs(g);r["species"]=sp
        prev=old[old.species.eq(sp)]
        j=r.merge(prev,on=KEYS,suffixes=("","_old"),validate="one_to_one")
        assert len(j)==len(r)==len(prev)
        for k in ["weight",*KINDS,*[k+"_opportunity" for k in KINDS]]:
            err=max(err,float(np.max(np.abs(j[k]-j[k+"_old"]))))
        assert err<1e-10
        checked+=1
        cc=climate_cells(g)
        if cc is None:
            missing.append(sp);continue
        v=q[q.species.eq(sp)].copy()
        for end in (1,2):
            c=cc.rename(columns={"ix":f"x{end}","iy":f"y{end}","thermal":f"thermal{end}","moisture":f"moisture{end}"})
            v=v.merge(c,on=["month",f"x{end}",f"y{end}"],how="left",validate="many_to_one")
        assert np.isfinite(v[["thermal1","thermal2","moisture1","moisture2"]]).all().all()
        v["thermal_distance_5C"]=(v.thermal1-v.thermal2).abs()/5
        v["moisture_distance_log"]=(v.moisture1-v.moisture2).abs()
        S,T,D,Y,overlap=sufficient(v)
        for k,val in zip(KINDS,Y):assert abs(val-float(ledger.loc[sp,k+"_difference"]))<1e-10
        rec={"species":sp,"genus":sp.split()[0],"pairs":len(v),"months":v.month.nunique(),"months_range_overlap_both":overlap}
        for i in range(3):
            rec[f"D_{i}"]=D[i]
            for k in range(3):rec[f"S_{i}_{k}"]=S[i,k]
            for k in range(2):rec[f"T_{i}_{k}"]=T[i,k]
        for k in range(2):rec[f"Y_{k}"]=Y[k]
        stats.append(rec);blocks.append(v)
    assert checked==377 and len(stats)+len(missing)==377
    t=pd.DataFrame(stats);ng=t.genus.nunique();n=len(t)
    Scols=[f"S_{i}_{k}" for i in range(3) for k in range(3)]
    Tcols=[f"T_{i}_{k}" for i in range(3) for k in range(2)]
    Dcols=[f"D_{i}" for i in range(3)];Ycols=[f"Y_{k}" for k in range(2)]
    fields=Scols+Tcols+Dcols+Ycols
    def fit(v,n):
        S=v[:9].reshape(3,3)/n;T=v[9:15].reshape(3,2)/n
        D=v[15:18]/n;Y=v[18:]/n
        return statistic(S,T,D,Y)
    v=t[fields].sum().to_numpy(float)
    f=fit(v,n) if n else None
    ok=n>=MIN_TAXA and ng>=MIN_GENERA and f is not None and f[1]>=.10
    res={"stage":"Matched geographic distance contrast conditional on thermal and moisture separation",
         "photo_sha256":PHOTO_SHA,"climate_sha256":BIO_ARCHIVE_SHA,"parent_zip_sha256":PARENT,
         "parent_species":377,"parent_pair_replayed_species":checked,"parent_max_error":err,
         "taxa":n,"genera":int(ng),"missing_climate_taxa":missing,
         "pairs":int(t.pairs.sum()),"species_months":int(t.months.sum()),"months_overlap_both_climate_ranges":int(t.months_range_overlap_both.sum()),
         "status":"estimable_exploratory" if ok else "insufficient_support_or_identifiability",
         "mean_far_minus_near_predictors":dict(zip(PRED,map(float,v[15:18]/n))),
         "unadjusted_same_support":dict(zip(KINDS,map(float,v[18:]/n))),
         "residual_far_variance_fraction":f[1] if f else None,"scaled_gram_condition":f[2] if f else None,
         "effects":{},"valid_bootstrap":0,
         "scope":"Equal species, matched months, and near/far band weights. Weighted regression with species-by-calendar-month intercepts, far indicator, absolute differences of sampled thermal normals (mean BIO1/BIO5, per 5 C) and moisture normals (mean log1p BIO12/BIO14). Same cell-month climate aggregation as earlier recurrence projection, not annual weather. Complete original observations per parent species. Four primary contrasts: joint fitted climate-associated portion of unadjusted far-near cross-product and conditional far coefficient, two representations. Exact linear decomposition on common support, not causal mediation or evidence that residual is genetic or neutral. Common slopes and linear functional form assumed; no exact climate matching. Range overlap and residual far variance are descriptive identifiability checks; no threshold search. Exploratory genus bootstrap does not establish spatial independence."}
    if ok:
        sums=t.groupby("genus",sort=True)[fields].sum().to_numpy(float)
        counts=t.groupby("genus",sort=True).size().to_numpy()
        ix=np.random.default_rng(SEED).integers(0,ng,size=(BOOT,ng))
        draws=[]
        for i in ix:
            k=fit(sums[i].sum(0),int(counts[i].sum()))
            if k is not None:draws.append(k[0])
        res["valid_bootstrap"]=len(draws)
        if len(draws)<.95*BOOT:res["status"]="unstable_bootstrap"
        else:
            ci=np.quantile(np.stack(draws),[.00625,.99375],axis=0)
            for j,k in enumerate(KINDS):
                res["effects"][k]={
                    "climate_component":{"estimate":float(f[0][0,j]),"family4_interval":ci[:,0,j].tolist()},
                    "conditional_far":{"estimate":float(f[0][1,j]),"family4_interval":ci[:,1,j].tolist()},
                    "thermal_contribution_descriptive":float(f[3][1,j]*v[16]/n),
                    "moisture_contribution_descriptive":float(f[3][2,j]*v[17]/n),
                    "thermal_slope":float(f[3][1,j]),"moisture_slope":float(f[3][2,j])}
    a.out.mkdir(parents=True,exist_ok=True)
    t.to_csv(a.out/"species_sufficient_statistics.csv",index=False)
    pd.concat(blocks,ignore_index=True).to_csv(a.out/"matched_climate_pairs.csv",index=False)
    (a.out/"results.json").write_text(json.dumps(res,indent=2,allow_nan=False)+"\n")
    print("FCP_DISTANCE_CLIMATE_COMPLETE",json.dumps(res,allow_nan=False),flush=True)
if __name__=="__main__":main()
