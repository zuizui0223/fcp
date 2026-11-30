#!/usr/bin/env python3
"""Direct within-species climate-distance vs colour-distance association.

All source photos retained in roster; all classifiable, climate-complete
photos used without observer splits. Photo pairs are descriptive units
within species, not independent replicates for inference.
"""
import argparse
import hashlib
import io
import json
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd

from fcp_full4475_hypothesis_census_20261021 import (
    SOURCE_SHA,BIO_ARCHIVE_SHA,TOTAL_ROWS,TOTAL_TAXA,CLASSIFIABLE_ROWS,
    PHOTO_LABELS,load_original,sample_climate,all_coords_ok,distance_km,
)

SEED=20261129
BOOT=3999
FAMILY=6
BIO=["BIO1","BIO5","BIO12","BIO14"]
# Fixed full-source climate scales from run 45971197518.
CLIMATE_SD=np.array([6.061166974482265,5.279546764748251,
                     .5671753802676377,1.1851403193177763])
LAND_SHA="a3398a827f9d8b5a3478c3096f94d15752d858cfd95c62be2fa4e48c0b45adf4"
MIN_PHOTOS=30
MIN_PAIRS=100
MIN_UNIQUE=.05
BIN_WIDTH=.10

def parent_ids(path):
    raw=path.read_bytes()
    assert hashlib.sha256(raw).hexdigest()==LAND_SHA
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        names=[n for n in z.namelist() if n.rsplit("/",1)[-1]=="species_climate_colour_landscape.csv.gz"]
        assert len(names)==1
        d=pd.read_csv(io.BytesIO(z.read(names[0])),compression="gzip")
    assert len(d)==4475 and d.inat_taxon_id.is_unique
    assert d.source_n.sum()==447500 and d.classifiable_n.sum()==227107
    required=[f"{k}_{r}" for r in (50,250)
              for k in ("thermal_partition","moisture_partition","colour_partition")]
    x=d.loc[(d.env_n>=20)&(d.env_cells>=5)&(d.colour_valid_n>=20)&d.repeated5.eq(True)].dropna(subset=required)
    assert len(x)==1258
    return set(x.inat_taxon_id.astype(int))

def demean(a,groups):
    a=np.asarray(a,float)
    cnt=np.bincount(groups)
    s=np.zeros((len(cnt),a.shape[1]))
    np.add.at(s,groups,a)
    return a-s[groups]/cnt[groups,None]

def regress(E,Y,logdist,groups):
    """Residualize on distance x season strata and within-bin log distance."""
    if len(E)<MIN_PAIRS:
        return {"status":"insufficient_pair_support"}
    sd=E.std(axis=0)
    if np.any(sd<=1e-8):
        return {"status":"constant_climate_distance"}
    E=(E-E.mean(axis=0))/sd
    a=demean(np.column_stack([E,Y,logdist]),groups)
    x=a[:,:2];y=a[:,2:4];g=a[:,4:5]
    if float((g*g).sum())>1e-12:
        x=x-g@(g.T@x)/float((g*g).sum())
        y=y-g@(g.T@y)/float((g*g).sum())
    unique=[]
    for j in range(2):
        target=x[:,j];other=x[:,1-j]
        den=float(other@other)
        residual=target-other*(float(other@target)/den) if den>1e-12 else target
        unique.append(float(np.mean(residual**2)))
    if min(unique)<MIN_UNIQUE or np.linalg.matrix_rank(x)!=2:
        return {"status":"low_unique_climate_distance_variation",
                "thermal_unique_fraction":unique[0],"moisture_unique_fraction":unique[1]}
    beta=np.linalg.lstsq(x,y,rcond=None)[0]
    assert np.isfinite(beta).all()
    return {"status":"estimable","thermal_unique_fraction":unique[0],"moisture_unique_fraction":unique[1],
            "thermal_pair_sd":float(sd[0]),"moisture_pair_sd":float(sd[1]),
            "categorical_thermal":float(beta[0,0]),"categorical_moisture":float(beta[1,0]),
            "continuous_thermal":float(beta[0,1]),"continuous_moisture":float(beta[1,1])}

def one(g):
    out={"source_classifiable":len(g),"climate_complete_n":0,"pair_n":0,"strata_n":0,
         "status":"insufficient_climate_complete_photos"}
    valid=all_coords_ok(g)&g.date.notna().to_numpy()&np.isfinite(g[BIO].to_numpy(float)).all(axis=1)
    g=g.loc[valid].reset_index(drop=True)
    out["climate_complete_n"]=len(g)
    if len(g)<MIN_PHOTOS:
        return out
    if (g.morph.value_counts()>=5).sum()<2:
        out["status"]="fewer_than_two_repeated_colour_categories"
        return out
    cell=np.column_stack([np.floor((90-g.latitude.to_numpy(float))*6),
                          np.floor((g.longitude.to_numpy(float)+180)*6)])
    cells,inv=np.unique(cell,axis=0,return_inverse=True)
    out["climate_cells"]=len(cells)
    if len(cells)<5:
        out["status"]="insufficient_climate_cells"
        return out
    u,v=np.triu_indices(len(g),1)
    # Different raster cells, and no pair from the same known observation.
    # Keep all photographers, including multiple photographs from an observer.
    obs=g.observation_id.to_numpy()
    distinct=(inv[u]!=inv[v])&~(pd.notna(obs[u])&pd.notna(obs[v])&(obs[u]==obs[v]))
    u,v=u[distinct],v[distinct]
    km=distance_km(g.latitude.to_numpy(float),g.longitude.to_numpy(float),u,v)
    logdist=np.log1p(km)
    month=g.date.dt.month.to_numpy(int)
    md=np.abs(month[u]-month[v]);md=np.minimum(md,12-md)
    season=np.select([md==0,md==1,md<=3],[0,1,2],default=3)
    strata=np.floor(logdist/BIN_WIDTH).astype(int)*4+season
    _,groups=np.unique(strata,return_inverse=True)
    keep=np.bincount(groups)[groups]>=3
    u,v=u[keep],v[keep]
    logdist=logdist[keep]
    _,groups=np.unique(groups[keep],return_inverse=True)
    out.update(pair_n=len(u),strata_n=len(np.unique(groups)),
               participating_photos=len(np.unique(np.r_[u,v])))
    if len(u)<MIN_PAIRS or out["participating_photos"]<20 or out["strata_n"]<2:
        out["status"]="insufficient_matched_pair_support"
        return out
    env=g[BIO].to_numpy(float)
    assert (env[:,2:]>=0).all()
    env[:,2:]=np.log1p(env[:,2:])
    env=env/CLIMATE_SD
    de=env[u]-env[v]
    E=np.column_stack([np.sqrt(np.mean(de[:,:2]**2,axis=1)),np.sqrt(np.mean(de[:,2:]**2,axis=1))])
    labels=pd.Categorical(g.morph,categories=PHOTO_LABELS).codes
    p=np.stack(g.palette_norm9.to_numpy())
    assert (labels>=0).all() and np.allclose(p.sum(axis=1),1)
    q=np.sqrt(p)
    Y=np.column_stack([(labels[u]!=labels[v]).astype(float),.5*np.sum((q[u]-q[v])**2,axis=1)])
    out.update(regress(E,Y,logdist,groups))
    return out

def summarize(d,seed):
    x=d.loc[d.status.eq("estimable")].copy()
    cols=["categorical_thermal","categorical_moisture","continuous_thermal","continuous_moisture"]
    A=x[cols].to_numpy(float)
    n=len(x);G=x.genus.nunique()
    if n<50 or G<30:
        return {"status":"insufficient_taxa","n":n,"genera":G}
    A=np.column_stack([A,A[:,0]-A[:,1],A[:,2]-A[:,3]])
    names=cols+["categorical_thermal_minus_moisture","continuous_thermal_minus_moisture"]
    codes,_=pd.factorize(x.genus,sort=True)
    sums=np.zeros((G,FAMILY))
    np.add.at(sums,codes,A)
    counts=np.bincount(codes,minlength=G)
    rng=np.random.default_rng(seed)
    draws=[]
    for _ in range(BOOT):
        w=np.bincount(rng.integers(G,size=G),minlength=G)
        draws.append(w@sums/(w@counts))
    bs=np.asarray(draws)
    ci=np.quantile(bs,[.025,.975],axis=0)
    sim=np.quantile(bs,[.025/FAMILY,1-.025/FAMILY],axis=0)
    return {"status":"estimable","n":n,"genera":G,"pair_instances_not_independent":int(x.pair_n.sum()),
            "median_species_pairs":float(x.pair_n.median()),
            "effects":{k:{"species_equal_mean":float(A[:,i].mean()),"median":float(np.median(A[:,i])),
                          "positive_fraction":float((A[:,i]>0).mean()),
                          "genus_ci95":ci[:,i].tolist(),"bonferroni6_approx95":sim[:,i].tolist()}
                       for i,k in enumerate(names)}}

def selftest():
    rng=np.random.default_rng(123)
    groups=np.repeat(np.arange(10),30)
    E=rng.normal(size=(len(groups),2))
    E=(E-E.mean(axis=0))/E.std(axis=0)
    logdist=groups+.01*rng.normal(size=len(groups))
    Y=np.column_stack([2*E[:,0]-E[:,1],E[:,0]+3*E[:,1]])+groups[:,None]*10
    r=regress(E,Y,logdist,groups)
    assert r["status"]=="estimable"
    assert np.allclose([r["categorical_thermal"],r["categorical_moisture"],
                        r["continuous_thermal"],r["continuous_moisture"]],[2,-1,1,3])
    print("FCP_PAIRED_CLIMATE_DISTANCE_SELFTEST_PASS")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("photos","worldclim-bio","landscape","out"):
        p.add_argument("--"+k,type=Path)
    p.add_argument("--self-test",action="store_true")
    a=p.parse_args()
    selftest()
    if a.self_test:return
    assert a.photos and a.worldclim_bio and a.landscape and a.out
    ids=parent_ids(a.landscape)
    raw,cl=load_original(a.photos)
    cl=sample_climate(cl,a.worldclim_bio)
    groups={int(t):g for t,g in cl.groupby("inat_taxon_id",sort=False)}
    rows=[]
    for tid,g in raw.groupby("inat_taxon_id",sort=True):
        row=dict(inat_taxon_id=int(tid),species=str(g.species.iloc[0]),
                 genus=str(g.species.iloc[0]).split()[0],
                 cohort=str(g.fcp_source_cohort.iloc[0]),matched_landscape_parent=int(tid) in ids)
        row.update(one(groups.get(int(tid),cl.iloc[:0])))
        rows.append(row)
    d=pd.DataFrame(rows)
    assert len(d)==TOTAL_TAXA and d.source_classifiable.sum()==CLASSIFIABLE_ROWS
    assert int(d.matched_landscape_parent.sum())==1258
    result={"source_photos":TOTAL_ROWS,"source_classified":CLASSIFIABLE_ROWS,"source_taxa":TOTAL_TAXA,
            "photo_sha256":SOURCE_SHA,"bio_sha256":BIO_ARCHIVE_SHA,
            "landscape_artifact_id":15184882647,"landscape_zip_sha256":LAND_SHA,
            "fixed_climate_sd":CLIMATE_SD.tolist(),"bootstrap":BOOT,"primary_family":FAMILY,
            "scope":"Exploratory species-equal associations of pairwise photo-colour dissimilarity with both thermal and moisture distances, conditional on log-distance bins, within-bin distance, calendar-month separation. Predictor unit is within-species SD of paired climate distances using fixed climate axis scales. All classifiable photos, no observer splits. Repeated pair instances are not independent; inference resamples genera of species estimates. The matched 1258-parent sensitivity uses overlapping data; no causal selection, population gene flow, or biological morph inference.",
            "status_counts":d.status.value_counts().to_dict(),
            "all_eligible":summarize(d,SEED),"matched_landscape_parent":summarize(d.loc[d.matched_landscape_parent],SEED+1)}
    a.out.mkdir(parents=True,exist_ok=True)
    d.to_csv(a.out/"species_pair_climate_association.csv.gz",index=False,compression={"method":"gzip","mtime":0},float_format="%.12g")
    (a.out/"results.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
    print("FCP_PAIRED_CLIMATE_DISTANCE_COMPLETE",json.dumps(result,allow_nan=False),flush=True)

if __name__=="__main__":
    main()
