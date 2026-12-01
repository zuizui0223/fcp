#!/usr/bin/env python3
"""Cross-year local seasonal sorting of photographic floral colour.
Compare only different-year conspecific photographs within a 0.5-degree cell
and 25 km, conditioning on the exact unordered pair of years and distance.
Calendar phase, not elapsed years or measured individual flowering phenology.
No observer split.
"""
import argparse,json
from pathlib import Path
import numpy as np
import pandas as pd
from fcp_full4475_hypothesis_census_20261021 import (
    SOURCE_SHA,TOTAL_ROWS,TOTAL_TAXA,CLASSIFIABLE_ROWS,PHOTO_LABELS,
    load_original,all_coords_ok,distance_km,
)
SEED=20261201
BOOT=3999
RADIUS=25.
YEARS=(2000,2025)
MIN_PAIRS=30
MIN_PHOTOS=10
MIN_RESID_SD_DAYS=7.
OUTCOMES=("categorical","continuous")

def demean(A,g):
    n=np.bincount(g)
    s=np.zeros((len(n),A.shape[1]))
    np.add.at(s,g,A)
    return A-s[g]/n[g,None]

def fit(days,km,Y,groups):
    # Fix geographic distance bins inside species x cell x year.
    # Further adjust continuous log distance inside these strata.
    A=demean(np.column_stack([days/30.,Y,np.log1p(km)]),groups)
    x=A[:,0];y=A[:,1:3];z=A[:,3]
    zz=float(z@z)
    if zz>1e-12:
        x=x-z*float(z@x)/zz
        y=y-z[:,None]*(z@y)[None,:]/zz
    df=len(x)-len(np.unique(groups))-int(zz>1e-12)-1
    residual_sd=float(np.sqrt(np.mean(x*x))*30)
    rec={"residual_df":int(df),"residual_day_sd":residual_sd}
    if df<10 or residual_sd<MIN_RESID_SD_DAYS:
        return dict(rec,status="insufficient_unique_date_variation")
    beta=(x@y)/(x@x)
    return dict(rec,status="estimable",categorical=float(beta[0]),continuous=float(beta[1]))

def one(g):
    out={"classifiable_n":len(g),"eligible_photo_n":0,"local_pairs_before_strata":0,
         "pair_n":0,"participating_photos":0,"strata":0,
         "repeated5":bool((g.morph.value_counts()>=5).sum()>=2),
         "status":"insufficient_local_pairs"}
    valid=(all_coords_ok(g)&g.date.notna().to_numpy()
        &g.date.dt.year.between(*YEARS).to_numpy()
        &g.observed_on.astype(str).str.match(r"^\d{4}-\d{2}-\d{2}(?:$|[T ])").to_numpy())
    g=g.loc[valid].reset_index(drop=True)
    out["eligible_photo_n"]=len(g)
    if len(g)<MIN_PHOTOS:return out
    lat=g.latitude.to_numpy(float);lon=g.longitude.to_numpy(float)
    cell=np.minimum(359,np.floor((90-lat)*2).astype(int))*720+np.floor((lon%360)*2).astype(int)
    year=g.date.dt.year.to_numpy(int)
    # Map each month/day to the same leap-year calendar so that identical
    # calendar dates in leap and nonleap years have exactly zero phase gap.
    day=pd.to_datetime("2000-"+g.date.dt.strftime("%m-%d"),format="%Y-%m-%d").dt.dayofyear.to_numpy(int)
    obs=g.observation_id.to_numpy()
    i,j=np.triu_indices(len(g),1)
    ok=(cell[i]==cell[j])&(year[i]!=year[j])
    ok&=~(pd.notna(obs[i])&pd.notna(obs[j])&(obs[i]==obs[j]))
    i,j=i[ok],j[ok]
    km=distance_km(lat,lon,i,j)
    ok=km<=RADIUS
    i,j,km=i[ok],j[ok],km[ok]
    out["local_pairs_before_strata"]=len(i)
    if len(i)<MIN_PAIRS:return out
    # bins: [0,1),[1,5),[5,10),[10,25] km.
    bins=np.searchsorted([1.,5.,10.],km,side="right")
    st=np.column_stack([cell[i],np.minimum(year[i],year[j]),np.maximum(year[i],year[j]),bins])
    _,groups=np.unique(st,axis=0,return_inverse=True)
    ok=np.bincount(groups)[groups]>=5
    i,j,km=i[ok],j[ok],km[ok]
    _,groups=np.unique(groups[ok],return_inverse=True)
    out.update(pair_n=len(i),participating_photos=len(np.unique(np.r_[i,j])),
               strata=len(np.unique(groups)))
    if len(i)<MIN_PAIRS or out["participating_photos"]<MIN_PHOTOS:return out
    days=np.abs(day[i]-day[j]).astype(float)
    days=np.minimum(days,366-days)
    out['participating_years']=int(len(np.unique(np.r_[year[i],year[j]])))
    labels=pd.Categorical(g.morph,categories=PHOTO_LABELS).codes
    p=np.stack(g.palette_norm9.to_numpy()).astype(float)
    assert (labels>=0).all() and np.allclose(p.sum(axis=1),1)
    q=np.sqrt(p)
    Y=np.column_stack([(labels[i]!=labels[j]).astype(float),.5*np.sum((q[i]-q[j])**2,axis=1)])
    out.update(mean_pair_day_gap=float(days.mean()),
               mean_pair_km=float(km.mean()),mean_categorical_mismatch=float(Y[:,0].mean()),
               mean_continuous_dissimilarity=float(Y[:,1].mean()))
    out.update(fit(days,km,Y,groups))
    return out

def summarize(d,seed):
    q=d.loc[d.status.eq("estimable")]
    n=len(q);G=q.genus.nunique()
    if n<50 or G<30:return {"status":"insufficient_species","n":n,"genera":int(G)}
    a=q[list(OUTCOMES)].to_numpy(float)
    codes,_=pd.factorize(q.genus,sort=True)
    sums=np.zeros((G,2));np.add.at(sums,codes,a)
    counts=np.bincount(codes,minlength=G)
    rng=np.random.default_rng(seed);draws=[]
    for _ in range(BOOT):
        w=np.bincount(rng.integers(G,size=G),minlength=G)
        draws.append(w@sums/(w@counts))
    bs=np.asarray(draws)
    ci=np.quantile(bs,[.025,.975],axis=0);fam=np.quantile(bs,[.0125,.9875],axis=0)
    return {"status":"estimable","n":n,"genera":int(G),
            "pair_instances_not_independent":int(q.pair_n.sum()),
            "participating_photos":int(q.participating_photos.sum()),
            "median_species_pairs":float(q.pair_n.median()),
            "median_residual_day_sd":float(q.residual_day_sd.median()),
            "effects":{k:{"species_equal_mean_per30days":float(a[:,j].mean()),
                          "median_per30days":float(np.median(a[:,j])),
                          "fraction_positive":float((a[:,j]>0).mean()),
                          "genus_ci95":ci[:,j].tolist(),"bonferroni2_approx95":fam[:,j].tolist()}
                       for j,k in enumerate(OUTCOMES)}}

def selftest():
    rng=np.random.default_rng(13)
    g=np.repeat(np.arange(6),30)
    days=rng.uniform(0,150,len(g));km=rng.uniform(0,25,len(g))
    Y=np.column_stack([.1*days/30+.2*np.log1p(km)+g,
                       -.05*days/30+.3*np.log1p(km)-g])
    a=fit(days,km,Y,g)
    assert a["status"]=="estimable" and np.allclose([a["categorical"],a["continuous"]],[.1,-.05])
    print("FCP_CROSSYEAR_SEASONAL_COLOUR_SELFTEST_PASS")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--photos",type=Path);p.add_argument("--out",type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args();selftest()
    if a.self_test:return
    assert a.photos and a.out
    raw,cl=load_original(a.photos)
    assert len(raw)==TOTAL_ROWS and len(cl)==CLASSIFIABLE_ROWS
    groups={int(t):g for t,g in cl.groupby("inat_taxon_id",sort=False)}
    rows=[]
    for tid,g in raw.groupby("inat_taxon_id",sort=True):
        tid=int(tid);s=str(g.species.iloc[0])
        rows.append(dict(inat_taxon_id=tid,species=s,genus=s.split()[0],
                    cohort=str(g.fcp_source_cohort.iloc[0]),**one(groups.get(tid,cl.iloc[:0]))))
    d=pd.DataFrame(rows)
    assert len(d)==TOTAL_TAXA and d.classifiable_n.sum()==CLASSIFIABLE_ROWS
    j={"source_taxa":TOTAL_TAXA,"source_photos":TOTAL_ROWS,"source_classified":CLASSIFIABLE_ROWS,
       "source_photo_sha256":SOURCE_SHA,"years":YEARS,"radius_km":RADIUS,"cell_degrees":.5,"same_year_pairs_excluded":True,"calendar_period_days":366,
       "min_stratum_pairs":5,"min_pairs":MIN_PAIRS,"min_photos":MIN_PHOTOS,
       "min_resid_sd_days":MIN_RESID_SD_DAYS,"bootstrap":BOOT,"primary_family":2,
       "scope":"Post hoc cross-year seasonal organization of photographic colour: different calendar years within same 0.5-degree cell and 25 km, condition on exact unordered year pair, cell, geographic distance bins, and continuous within-bin log distance. Circular date gap on common leap-year calendar, unit 30 days. Species-equal mean conditional slopes; genus bootstrap, pair instances not independent. No primary colour variation gate; repeated5 panel descriptive. Cross-year associations do not prove recurring year-specific phenological trajectories, individual flowering times, biological morphs, or reproductive isolation. Same source as within-year analysis, no observer split.",
       "status_counts":d.status.value_counts().to_dict(),
       "primary":summarize(d,SEED),"repeated5_descriptive":summarize(d[d.repeated5],SEED+1)}
    a.out.mkdir(parents=True,exist_ok=True)
    d.to_csv(a.out/"species_crossyear_seasonal_colour.csv.gz",index=False,compression={"method":"gzip","mtime":0},float_format="%.12g")
    (a.out/"results.json").write_text(json.dumps(j,indent=2,allow_nan=False)+"\n")
    print("FCP_CROSSYEAR_SEASONAL_COLOUR_COMPLETE",json.dumps(j,allow_nan=False),flush=True)
if __name__=="__main__":main()
